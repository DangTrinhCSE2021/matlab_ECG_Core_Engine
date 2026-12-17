classdef ECGCoreEngine < handle
% ECGCoreEngine  Signal processing and safety supervisor of the Cardiac Digital Twin.
%
%   eng   = ECGCoreEngine(360);               % sampling rate in Hz
%   frame = eng.processFrame(x);              % x: new samples in mV (36 samples = 0.1 s)
%   frame = eng.processFrame(x, leadOff);     % leadOff: true if the hardware confirms a loose lead
%   eng.setLimits(50, 110);                   % alarm limits in bpm
%   eng.acknowledge();                        % the nurse has checked the patient
%
%   frame.bpm, frame.sqi, frame.isValidSensor, frame.PR, frame.QRS, frame.QTc (ms), ...
%   frame.stateCode: 0 NORMAL, 1 WARNING, 2 CRITICAL_ALARM, 3 SENSOR_FAULT, 4 INITIALISING
%
%   No toolbox is needed. Student simulator, not for use on patients.

    properties (Constant)
        NORMAL = 0; WARNING = 1; CRITICAL_ALARM = 2; SENSOR_FAULT = 3; INITIALISING = 4;
        StateNames = {'NORMAL', 'WARNING', 'CRITICAL_ALARM', 'SENSOR_FAULT', 'INITIALISING'};
    end

    properties
        SupervisorMode = 'proposed';  % 'proposed' (Exercise 09) or 'documented' (November design)
        SqiLimit    = 65;     % percent
        FlatLimit   = 0.02;   % mV, standard deviation that counts as flat
        FlatWindow  = 2;      % s, has to cover one beat interval at 30 bpm
        ClipLevel   = 5;      % mV, limit of the 10 mV input range
        NumRR       = 8;      % RR intervals in the median
        MinRR       = 3;      % RR intervals needed for a first rate
        MaxBeatGap  = 3;      % s without a beat before the rate is lowered (Inf = off)
        HoldTime    = 5;      % s of normal rate before an acknowledged alarm ends
        SqiWindow   = 5;      % s
    end

    properties (SetAccess = private)
        Fs; LowHR = 50; HighHR = 110;
        SystemState = 4;      % current state code
        BeatTimes = [];       % s, R peaks found so far (last 30)
    end

    properties (Access = private)
        n = 0;                               % samples received so far
        first = 1;                           % absolute number of the first buffered sample
        x = []; y = []; d = []; m = [];      % raw, band-pass, slope, integrated energy
        b; a; zb; zd; zm;                    % filter coefficients and states
        lastGood = 0;
        learnFrom = 1; learned = false; scan = 2; cur = 0;
        spk = 0; npk = 0; last = -Inf; lastSlope = 0; cand = zeros(0, 4);
        R = []; Rraw = []; rr = [];          % beats (filtered, raw position), RR intervals
        badSamples = 0; wasFlat = false;
        flatFrom = 1;                        % the flatline check starts again after a lead-off
        latched = false; acked = false; okTime = 0; hasRate = false;
        PR = NaN; QRS = NaN; QTc = NaN;
    end

    methods
        function obj = ECGCoreEngine(fs)
            if nargin < 1, fs = 360; end
            if ~(isnumeric(fs) && isscalar(fs) && isfinite(fs) && fs >= 100 && fs <= 2000)
                error('ECGCoreEngine:fs', 'The sampling rate must be between 100 and 2000 Hz.');
            end
            obj.Fs = fs;
            [obj.b, obj.a] = ECGCoreEngine.bandpass(5, 15, fs);
            obj.zb = zeros(1, 4); obj.zd = zeros(1, 4);
            obj.zm = zeros(1, floor(0.15 * fs) - 1);
        end

        function setLimits(obj, low, high)
            if ~(isscalar(low) && isscalar(high) && low >= 20 && high <= 250 && low < high)
                error('ECGCoreEngine:limits', 'Limits rejected: 20 <= low < high <= 250 bpm. The old limits stay active.');
            end
            obj.LowHR = low; obj.HighHR = high;
        end

        function acknowledge(obj)
            if obj.latched, obj.acked = true; end
        end

        function f = processFrame(obj, xNew, leadOff)
            t0 = tic;
            if nargin < 3, leadOff = false; end
            if isempty(xNew) || ~isnumeric(xNew)
                error('ECGCoreEngine:frame', 'A frame needs at least one numeric sample.');
            end
            xNew = double(xNew(:)');

            % --- 1. signal check
            bad = ~isfinite(xNew);
            corrupt = any(bad) || mean(abs(xNew) >= obj.ClipLevel) >= 0.5;
            for i = find(bad)                % the filters must never see NaN
                if i == 1, xNew(i) = obj.lastGood; else, xNew(i) = xNew(i - 1); end
            end
            obj.lastGood = xNew(end);
            obj.append(xNew);
            w = round(obj.FlatWindow * obj.Fs);
            if leadOff, obj.flatFrom = obj.n + 1; end
            flat = min(numel(obj.x), obj.n - obj.flatFrom + 1) >= w && std(obj.x(end - w + 1:end), 1) < obj.FlatLimit;
            valid = ~(corrupt || flat || leadOff);

            if valid
                if obj.wasFlat || obj.badSamples > obj.Fs   % signal is back: old beats are out of date
                    obj.restartDetector(obj.n - numel(xNew) + 1);
                end
                obj.badSamples = 0; obj.wasFlat = false;
            else
                obj.badSamples = obj.badSamples + numel(xNew);
                obj.wasFlat = obj.wasFlat || flat || leadOff;
            end

            % --- 2. beats, rate, quality
            nBeats = numel(obj.R); lastBeat = obj.lastR();
            if valid, obj.detect(); end
            [sqi, clean] = obj.quality(numel(xNew));
            if valid, bpm = obj.rate(); else, bpm = NaN; end

            % --- 3. intervals, only after a new beat and with good quality
            if ~valid || sqi < obj.SqiLimit || isnan(bpm)
                obj.PR = NaN; obj.QRS = NaN; obj.QTc = NaN;
            elseif numel(obj.R) ~= nBeats || obj.lastR() ~= lastBeat
                obj.intervals();
            end

            % --- 4. decision
            [code, alarm] = obj.evaluateSafetySupervisor(bpm, sqi, valid, flat, leadOff, numel(xNew) / obj.Fs);

            f.time = obj.n / obj.Fs;  f.filtered = clean;
            f.bpm = bpm;              f.sqi = sqi;
            f.isValidSensor = valid;  f.isFlat = flat;  f.leadOff = logical(leadOff);
            f.PR = obj.PR; f.QRS = obj.QRS; f.QTc = obj.QTc; f.RMSSD = obj.rmssd();
            f.beatTimes = obj.BeatTimes;
            f.stateCode = code; f.stateName = obj.StateNames{code + 1}; f.alarmActive = alarm;
            f.execMs = 1000 * toc(t0);
        end

        function [code, alarm] = evaluateSafetySupervisor(obj, bpm, sqi, valid, flat, leadOff, dt)
        % One step of the state machine. It can be tested alone with any input values.
            if nargin < 7, dt = 0.1; end
            inLimits = bpm >= obj.LowHR && bpm <= obj.HighHR;       % false for NaN
            switch obj.SupervisorMode
                case 'proposed'
                    rateBad = valid && ~isnan(bpm) && ~inLimits;
                    if valid && ~isnan(bpm), obj.hasRate = true; end
                    if ~valid, obj.hasRate = false; end
                    if (flat && ~leadOff) || rateBad
                        if ~obj.latched, obj.acked = false; end
                        obj.latched = true; obj.okTime = 0;
                    elseif valid && inLimits
                        obj.okTime = obj.okTime + dt;
                    else
                        obj.okTime = 0;
                    end
                    if obj.latched && obj.acked && obj.okTime >= obj.HoldTime - 1e-9
                        obj.latched = false; obj.acked = false;
                    end
                    if obj.latched,            code = obj.CRITICAL_ALARM;
                    elseif ~valid,             code = obj.SENSOR_FAULT;
                    elseif ~obj.hasRate,       code = obj.INITIALISING;
                    elseif sqi < obj.SqiLimit, code = obj.WARNING;
                    else,                      code = obj.NORMAL;
                    end
                case 'documented'            % state diagram of 17 November 2026, with its known defects
                    code = obj.SystemState;
                    if code == obj.INITIALISING, code = obj.NORMAL; end
                    if isnan(bpm), inLimits = true; end             % no rate yet: stays as it is
                    switch code
                        case obj.NORMAL
                            if ~valid, code = obj.SENSOR_FAULT;
                            elseif ~inLimits, code = obj.CRITICAL_ALARM;
                            elseif sqi < obj.SqiLimit, code = obj.WARNING; end
                        case obj.WARNING
                            if ~valid, code = obj.SENSOR_FAULT;
                            elseif sqi >= obj.SqiLimit, code = obj.NORMAL; end
                        case obj.CRITICAL_ALARM
                            if ~valid, code = obj.SENSOR_FAULT;
                            elseif inLimits, code = obj.NORMAL; end
                        case obj.SENSOR_FAULT
                            if valid && inLimits, code = obj.CRITICAL_ALARM; end
                    end
                otherwise
                    error('ECGCoreEngine:mode', 'SupervisorMode must be ''proposed'' or ''documented''.');
            end
            obj.SystemState = code;
            alarm = code == obj.CRITICAL_ALARM || code == obj.SENSOR_FAULT;
        end
    end

    methods (Access = private)
        function append(obj, s)
            [v, obj.zb] = filter(obj.b, obj.a, s, obj.zb);
            [g, obj.zd] = filter([1 2 0 -2 -1] * obj.Fs / 8, 1, v, obj.zd);
            N = floor(0.15 * obj.Fs);
            [e, obj.zm] = filter(ones(1, N) / N, 1, g .^ 2, obj.zm);
            obj.x = [obj.x s]; obj.y = [obj.y v]; obj.d = [obj.d g]; obj.m = [obj.m e];
            obj.n = obj.n + numel(s);
            cut = numel(obj.x) - 12 * round(obj.Fs);                % keep the last 12 s
            if cut > 0
                obj.x(1:cut) = []; obj.y(1:cut) = []; obj.d(1:cut) = []; obj.m(1:cut) = [];
                obj.first = obj.first + cut;
            end
        end

        function restartDetector(obj, from)
            obj.learnFrom = from; obj.learned = false; obj.cur = 0; obj.last = -Inf;
            obj.cand = zeros(0, 4); obj.R = []; obj.Rraw = []; obj.rr = [];
        end

        function detect(obj)
        % Pan-Tompkins: local maxima of the energy m, one per 200 ms, adaptive threshold
            o = obj.first - 1; ref = floor(0.2 * obj.Fs);
            if ~obj.learned
                if obj.n - obj.learnFrom + 1 < 2 * obj.Fs, return; end
                from = max(obj.learnFrom, obj.first);
                s = obj.m(from - o + floor(obj.Fs / 2) : from - o + floor(2 * obj.Fs) - 1);
                obj.spk = 0.5 * max(s); obj.npk = 0.5 * mean(s);
                obj.learned = true; obj.scan = max(from + 1, obj.first + 1);
            end
            obj.scan = max(obj.scan, obj.first + 1);
            for i = obj.scan : obj.n - 1
                k = i - o;
                if obj.m(k) > obj.m(k - 1) && obj.m(k) >= obj.m(k + 1)
                    if obj.cur > 0 && i - obj.cur < ref
                        if obj.m(k) > obj.m(obj.cur - o), obj.cur = i; end
                    else
                        if obj.cur > 0, obj.decide(obj.cur); end
                        obj.cur = i;
                    end
                end
            end
            obj.scan = obj.n;
            if obj.cur > 0 && obj.n - obj.cur >= ref                 % no larger peak can follow
                obj.decide(obj.cur); obj.cur = 0;
            end
        end

        function decide(obj, i)
        % Beat or noise? Includes search-back and T-wave test.
            o = obj.first - 1; k = i - o; N = floor(0.15 * obj.Fs); ref = floor(0.2 * obj.Fs);
            if k < 1, return; end
            mi = obj.m(k); slope = max(abs(obj.d(max(1, k - N):k)));
            lo = max(1, k - floor(0.22 * obj.Fs)); [~, p] = max(abs(obj.y(lo:k)));
            c = [i, mi, slope, lo + p - 1 + o];
            th = obj.npk + 0.25 * (obj.spk - obj.npk);
            if numel(obj.rr) >= 2 && i - obj.last > 1.66 * mean(obj.rr(max(1, end - 7):end))
                q = obj.cand;
                q = q(q(:, 1) - obj.last > ref & q(:, 2) > 0.5 * th & q(:, 3) > 0.5 * obj.lastSlope, :);
                if ~isempty(q)
                    [~, j] = max(q(:, 2)); obj.accept(q(j, :), 0.25);
                end
                obj.cand = zeros(0, 4); th = obj.npk + 0.25 * (obj.spk - obj.npk);
            end
            tWave = i - obj.last < 0.36 * obj.Fs && slope < 0.5 * obj.lastSlope;
            if mi > th && ~tWave && i - obj.last >= ref
                obj.accept(c, 0.125); obj.cand = zeros(0, 4);
            else
                obj.npk = 0.125 * mi + 0.875 * obj.npk; obj.cand(end + 1, :) = c;
            end
        end

        function accept(obj, c, w)
            obj.spk = w * c(2) + (1 - w) * obj.spk; r = c(4);
            if ~isempty(obj.R)
                if r - obj.R(end) < floor(0.2 * obj.Fs), return; end
                obj.rr(end + 1) = r - obj.R(end);
            end
            o = obj.first - 1;                                       % apex in the raw signal for the display
            lo = max(1, r - o - round(0.12 * obj.Fs)); hi = min(numel(obj.x), r - o + round(0.02 * obj.Fs));
            s = obj.x(lo:hi); [~, p] = max(abs(s - median(s)));
            obj.R(end + 1) = r; obj.Rraw(end + 1) = lo + p - 1 + o;
            obj.last = c(1); obj.lastSlope = c(3);
            if numel(obj.R) > 30, obj.R(1) = []; obj.Rraw(1) = []; end
            if numel(obj.rr) > 30, obj.rr(1) = []; end
            obj.BeatTimes = (obj.Rraw - 1) / obj.Fs;
        end

        function r = lastR(obj)
            if isempty(obj.R), r = 0; else, r = obj.R(end); end
        end

        function bpm = rate(obj)
            bpm = NaN; k = min(obj.NumRR, numel(obj.rr));
            if k >= obj.MinRR, bpm = 60 * obj.Fs / median(obj.rr(end - k + 1:end)); end
            if obj.learned       % beats stop, but the line is not flat: do not keep an old rate
                gap = (obj.n - max(obj.lastR(), obj.learnFrom + 2 * obj.Fs)) / obj.Fs;
                if gap > obj.MaxBeatGap, bpm = min([bpm, 60 / gap]); end
            end
        end

        function [sqi, clean] = quality(obj, nNew)
        % Share of signal power that is left after wavelet denoising
            s = obj.x(max(1, end - round(obj.SqiWindow * obj.Fs) + 1):end);
            z = s; sqi = 0;
            if numel(s) >= 128
                z = ECGCoreEngine.denoise(s); pz = var(z, 1);
                sqi = 100 * pz / (pz + var(s - z, 1) + 1e-12);
            end
            clean = z(max(1, end - nNew + 1):end);
        end

        function v = rmssd(obj)
        % Only neighbouring normal intervals: 20 % or more away from the median means ectopic
            v = NaN; if numel(obj.rr) < 6, return; end
            q = obj.rr / obj.Fs; ok = abs(q / median(q) - 1) < 0.2;
            e = diff(q); e = e(ok(1:end - 1) & ok(2:end));
            if numel(e) >= 5, v = 1000 * sqrt(mean(e .^ 2)); end
        end

        function intervals(obj)
        % PR, QRS and QTc from the median of the last normal beats (slope and tangent method)
            obj.PR = NaN; obj.QRS = NaN; obj.QTc = NaN;
            if numel(obj.rr) < 5, return; end
            k = min(obj.NumRR, numel(obj.rr)); q = obj.rr(end - k + 1:end); med = median(q); fs = obj.Fs;
            pos = obj.Rraw(end - k + 1:end); pos = pos(abs(q / med - 1) < 0.2);
            pre = round(0.35 * fs); post = round(min(0.6, 0.7 * med / fs) * fs); o = obj.first - 1;
            pos = pos(pos - o - pre >= 1 & pos - o + post <= numel(obj.x));
            if numel(pos) < 3, return; end
            B = zeros(numel(pos), pre + post + 1);
            for i = 1:numel(pos), B(i, :) = obj.x(pos(i) - o + (-pre:post)); end
            s = conv(median(B, 1), [1 2 3 2 1] / 9, 'same'); g = [0, (s(3:end) - s(1:end - 2)) / 2, 0] * fs;
            g([1:4, end - 3:end]) = 0; r0 = pre + 1; hold = max(2, round(0.012 * fs));
            top = max(abs(g(r0 - round(0.05 * fs):r0 + round(0.05 * fs)))); quiet = abs(g) < 0.06 * top;
            on = 0; off = 0;
            for i = r0 - round(0.02 * fs) : -1 : max(hold + 1, r0 - round(0.14 * fs))
                if all(quiet(i - hold + 1:i)), on = i; break; end
            end
            for i = r0 + round(0.02 * fs) : min(numel(s) - hold, r0 + round(0.16 * fs))
                if all(quiet(i:i + hold - 1)), off = i; break; end
            end
            if on == 0 || off == 0, return; end
            obj.QRS = 1000 * (off - on) / fs; base = median(s(on - hold + 1:on));

            w = off + round(0.06 * fs) : numel(s) - 4;               % T wave
            if numel(w) > 10
                [h, i] = max(abs(s(w) - base)); tp = w(i); sg = sign(s(tp) - base);
                if h > 0.05 && i < numel(w) - 5
                    [v, j] = min(sg * g(tp:w(end))); j = tp + j - 1;
                    if v < 0
                        te = j + sg * (s(j) - base) / -v * fs;
                        if te < numel(s) + 0.05 * fs, obj.QTc = 1000 * (te - on) / fs / sqrt(med / fs); end
                    end
                end
            end
            irregular = std(q) / mean(q) > 0.1;                      % no reliable P wave, e.g. atrial fibrillation
            w = max(5, on - round(0.22 * fs)) : on - round(0.03 * fs);
            if ~irregular && numel(w) > 10
                [h, i] = max(s(w) - base); pp = w(i);
                if h > 0.04 && i > 5 && i < numel(w)
                    [v, j] = max(g(w(1):pp)); j = w(1) + j - 1;
                    if v > 0, obj.PR = 1000 * (on - (j - (s(j) - base) / v * fs)) / fs; end
                end
            end
        end
    end

    methods (Static)
        function [b, a] = bandpass(f1, f2, fs)
        % Butterworth band-pass, order 2 (same result as butter(2, [f1 f2]/(fs/2)))
            w = 2 * tan(pi * [f1 f2] / fs); bw = w(2) - w(1); w0 = sqrt(w(1) * w(2));
            p = exp(1i * pi * [3 5] / 4) * bw / 2; q = sqrt(p .^ 2 - w0 ^ 2); s = [p + q, p - q];
            a = real(poly((2 + s) ./ (2 - s)));
            b = real(bw ^ 2 * 4 / prod(2 - s)) * [1 0 -2 0 1];
        end

        function y = denoise(x)
        % Symlet-4 wavelet, 4 levels, soft threshold (Donoho, 1995)
            L = 4; h = ECGCoreEngine.sym4(); D = cell(1, L); A = x;
            for i = 1:L, [A, D{i}] = ECGCoreEngine.dwt1(A, h); end
            lam = median(abs(D{1})) / 0.6745 * sqrt(2 * log(numel(x)));
            for i = L:-1:1
                c = sign(D{i}) .* max(abs(D{i}) - lam, 0);
                A = ECGCoreEngine.idwt1(A(1:numel(c)), c, h);
            end
            y = A(1:numel(x));
        end

        function h = sym4()
            h = [-0.07576571478927333, -0.02963552764599851, 0.49761866763201545, 0.8037387518059161, ...
                  0.29785779560527736, -0.09921954357684722, -0.012603967262037833, 0.0322231006040427];
        end

        function [A, D] = dwt1(x, h)
            g = fliplr(h) .* [-1 1 -1 1 -1 1 -1 1]; e = [x(7:-1:1), x, x(end:-1:end - 6)];
            A = conv(e, h, 'valid'); D = conv(e, g, 'valid'); A = A(2:2:end); D = D(2:2:end);
        end

        function x = idwt1(A, D, h)
            g = fliplr(h) .* [-1 1 -1 1 -1 1 -1 1]; n = numel(A);
            ua = zeros(1, 2 * n - 1); ud = ua; ua(1:2:end) = A; ud(1:2:end) = D;
            x = conv(ua, fliplr(h)) + conv(ud, fliplr(g)); x = x(7:2 * n);
        end
    end
end
