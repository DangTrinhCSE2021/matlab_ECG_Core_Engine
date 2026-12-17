function testECGCoreEngine(recordDir)
% testECGCoreEngine            quick tests with simulated signals
% testECGCoreEngine('mitdb')   also runs MIT-BIH records 100, 106, 201 and 207 (about 20 minutes in Octave)
    nFail = 0;
    function check(name, ok, info)
        if nargin < 3, info = ''; end
        if ok, r = 'ok  '; else, r = 'FAIL'; nFail = nFail + 1; end
        fprintf('%s  %-58s %s\n', r, name, info);
    end

    fprintf('--- Supervisor scenarios (Table 6)\n');
    [S, want] = scenarios();
    for mode = {'documented', 'proposed'}
        for i = 1:numel(S)
            got = runSupervisor(S{i}, mode{1}); w = want.(mode{1}){i};
            check(sprintf('%s S%d', mode{1}, i), isequal(got, w), mat2str(got));
        end
    end

    fprintf('--- Signal processing\n');
    x = cos((1:1800) / 7) + (1:1800) / 900; h = ECGCoreEngine.sym4();
    [A, D] = ECGCoreEngine.dwt1(x, h); r = ECGCoreEngine.idwt1(A, D, h);
    check('wavelet: perfect reconstruction', max(abs(r(1:1800) - x)) < 1e-9);
    for bpm = [35 45 60 75 100 150]
        [~, f] = run(ecg(bpm, 25), 'proposed');
        check(sprintf('rate %d bpm', bpm), abs(f.bpm - bpm) < 1, sprintf('%.1f bpm', f.bpm));
    end
    [~, f] = run(ecg(60, 25), 'proposed');
    check('PR  (simulated: 168 ms)', abs(f.PR - 168) <= 20, sprintf('%.0f ms', f.PR));
    check('QRS (simulated:  94 ms)', abs(f.QRS - 94) <= 20, sprintf('%.0f ms', f.QRS));
    check('QTc (simulated: 406 ms)', abs(f.QTc - 406) <= 30, sprintf('%.0f ms', f.QTc));
    check('time per frame below 50 ms', f.execMs < 50, sprintf('%.1f ms', f.execMs));

    fprintf('--- Faults in the whole chain (proposed supervisor)\n');
    fs = 360; n = ecg(75, 40); C = 2; F = 3; I = 4;
    s = run(n, 'proposed');
    check('normal signal: INITIALISING, then NORMAL', s(1) == I && all(s(60:end) == 0), sprintf('normal after %.1f s', find(s == 0, 1) / 10));
    z = n; z(15 * fs + 1:end) = 0; s = run(z, 'proposed'); t = find(s == C, 1) / 10 - 15;
    check('asystole raises CRITICAL_ALARM', ~isempty(t) && t < 2.5, sprintf('after %.1f s', t));
    z = 0.004 * sin(1:numel(n)); s = run(z, 'proposed');
    check('asystole from the start is not silent', s(end) == C);
    z = n; z(15 * fs + 1:end) = 0.06 * sin((1:numel(n) - 15 * fs) / 30); s = run(z, 'proposed'); t = find(s == C, 1) / 10 - 15;
    check('no beats, but line not flat', ~isempty(t) && t < 4, sprintf('alarm after %.1f s', t));
    z = [n(1:15 * fs), zeros(1, 5 * fs), ecg(150, 15)]; lo = false(1, 350); lo(151:200) = true; s = run(z, 'proposed', lo);
    check('lead-off: SENSOR_FAULT, then alarm at 150 bpm', all(s(151:200) == F) && ~any(s(201:end) == 0) && s(end) == C, ...
          sprintf('alarm %.1f s after the lead is back', find(s(201:end) == C, 1) / 10));
    z = [n(1:15 * fs), zeros(1, 5 * fs), ecg(75, 15)]; s = run(z, 'proposed', lo);
    check('lead-off: no false alarm when 75 bpm returns', ~any(s == C) && s(end) == 0, ...
          sprintf('normal %.1f s after the lead is back', find(s(201:end) == 0, 1) / 10));
    z = [n(1:15 * fs), zeros(1, 20 * fs)]; s = run(z, 'proposed', lo);
    check('lead back, but heart has stopped: alarm', s(end) == C, sprintf('after %.1f s', find(s(201:end) == C, 1) / 10));
    z = n; z(15 * fs + 5) = NaN; s = run(z, 'proposed');
    check('one NaN: one faulty frame, then NORMAL', s(151) == F && s(152) == 0);
    z = n; z(15 * fs + 1:17 * fs) = 5; s = run(z, 'proposed');
    check('clipping raises SENSOR_FAULT', s(152) == F);

    e = ECGCoreEngine(360); ok = false;
    try, e.setLimits(120, 60); catch, ok = true; end
    check('reversed limits are rejected', ok && e.LowHR == 50 && e.HighHR == 110);
    e.evaluateSafetySupervisor(160, 90, true, false, false); e.acknowledge();
    for k = 1:49, c1 = e.evaluateSafetySupervisor(80, 90, true, false, false); end
    c2 = e.evaluateSafetySupervisor(80, 90, true, false, false);
    check('acknowledged alarm ends after 5 s of normal rate', c1 == C && c2 == 0);

    if nargin > 0, records(recordDir); end
    if nFail == 0, fprintf('\nAll tests passed.\n'); else, fprintf('\n%d test(s) FAILED.\n', nFail); end
end

% ---------------------------------------------------------------- records
function records(dirName)
    fprintf('--- MIT-BIH records (tolerance 150 ms, flutter episodes excluded from the beat count)\n');
    fprintf('record  beats    TP   FN   FP      Se     PPV   alarm starts   SQI median   PR available   longest frame\n');
    for r = [100 106 201 207]
        [x, ref, vf] = readRecord(dirName, r);
        [~, ~, B, rec] = run(x, 'documented');
        inside = @(t) any(t(:) >= vf(:, 1)' & t(:) <= vf(:, 2)', 2)';
        if isempty(vf), inside = @(t) false(1, numel(t)); end
        [tp, fn, fp] = match(ref(~inside(ref)), B(~inside(B)), 54);
        st = rec.state == 2; starts = sum(diff([0 st]) == 1);
        fprintf('%5d %7d %6d %4d %4d %7.2f %7.2f %10d %14.1f %13.0f %% %12.1f ms\n', r, tp + fn, tp, fn, fp, ...
            100 * tp / (tp + fn), 100 * tp / (tp + fp), starts, median(rec.sqi), 100 * mean(~isnan(rec.PR)), max(rec.ms));
    end
    fprintf('--- Record 207: flutter episodes with CRITICAL_ALARM (Table 10)\n');
    [x, ~, vf] = readRecord(dirName, 207); rand('state', 1); randn('state', 1);
    for a = [0 0.2 0.3 0.5]
        z = filter([1 -3 3 -1], 1, randn(size(x))); z = a * z / std(z);
        [~, ~, ~, rec] = run(x + z, 'documented'); t = (1:numel(rec.bpm)) * 36; hit = zeros(1, 2); late = 0;
        for k = 1:2
            modes = {'documented', 'proposed'}; e = ECGCoreEngine(360); e.SupervisorMode = modes{k}; c = zeros(size(t));
            for i = 1:numel(t)
                e.acknowledge();
                c(i) = e.evaluateSafetySupervisor(rec.bpm(i), rec.sqi(i), rec.valid(i), rec.flat(i), false);
            end
            for j = 1:size(vf, 1)
                q = find(c == 2 & t >= vf(j, 1) & t <= vf(j, 2), 1); hit(k) = hit(k) + ~isempty(q);
                if k == 2 && ~isempty(q), late = max(late, (t(q) - vf(j, 1)) / 360); end
            end
        end
        fprintf('noise %.1f mV: documented %d of %d, proposed %d of %d, slowest alarm %.1f s\n', a, hit(1), size(vf, 1), hit(2), size(vf, 1), late);
    end
end

function [x, beats, vf] = readRecord(dirName, r)
% First channel of a format 212 record in mV, beat positions and flutter episodes
    p = fullfile(dirName, num2str(r)); f = fopen([p '.dat']);
    if f < 0, error('Record %d not found in %s', r, dirName); end
    b = fread(f, [3 Inf], 'uint8'); fclose(f);
    x = b(1, :) + 256 * mod(b(2, :), 16); x(x > 2047) = x(x > 2047) - 4096; x = (x - 1024) / 200;
    f = fopen([p '.atr']); w = fread(f, Inf, 'uint16', 0, 'ieee-le'); fclose(f);
    i = 1; t = 0; beats = []; s = []; e = []; isBeat = [1:13 25 30 34 35 38 41];
    while i <= numel(w)
        k = floor(w(i) / 1024); v = mod(w(i), 1024); i = i + 1;
        if k == 0 && v == 0, break; end
        if k == 59, t = t + w(i) * 65536 + w(i + 1); i = i + 2;
        elseif k == 63, i = i + ceil(v / 2);
        elseif k < 60
            t = t + v;
            if any(k == isBeat), beats(end + 1) = t; elseif k == 32, s(end + 1) = t; elseif k == 33, e(end + 1) = t; end
        end
    end
    vf = [s(:) e(:)];
end

function [tp, fn, fp] = match(ref, det, tol)
    i = 1; j = 1; tp = 0; fn = 0; fp = 0;
    while i <= numel(ref) && j <= numel(det)
        if abs(ref(i) - det(j)) <= tol, tp = tp + 1; i = i + 1; j = j + 1;
        elseif ref(i) < det(j), fn = fn + 1; i = i + 1;
        else, fp = fp + 1; j = j + 1; end
    end
    fn = fn + numel(ref) - i + 1; fp = fp + numel(det) - j + 1;
end

% ---------------------------------------------------------------- helpers
function [state, f, beats, rec] = run(x, mode, leadOff)
    e = ECGCoreEngine(360); e.SupervisorMode = mode; n = floor(numel(x) / 36);
    if nargin < 3, leadOff = false(1, n); end
    state = zeros(1, n); beats = []; rec.bpm = state; rec.sqi = state; rec.valid = state; rec.flat = state; rec.ms = state; rec.PR = state;
    for k = 1:n
        f = e.processFrame(x(36 * k - 35:36 * k), leadOff(k)); state(k) = f.stateCode;
        rec.bpm(k) = f.bpm; rec.sqi(k) = f.sqi; rec.valid(k) = f.isValidSensor; rec.flat(k) = f.isFlat; rec.ms(k) = f.execMs; rec.PR(k) = f.PR;
        b = round(f.beatTimes * 360) + 1;
        if isempty(beats), beats = b; else, beats = [beats, b(b > beats(end))]; end
    end
    rec.state = state;
end

function x = ecg(bpm, T)
% Simulated Lead II signal, R wave about 1 mV
    t = (0:T * 360 - 1) / 360; x = 0.005 * sin(1e4 * t .^ 1.5); rr = 60 / bpm; q = min(1, sqrt(rr));
    W = [.15 -.17*q .022; -.1 -.03 .008; 1 0 .010; -.2 .03 .009; .3 .27*q .045*q];
    for b = 0.5:rr:T
        for i = 1:5, x = x + W(i, 1) * exp(-.5 * ((t - b - W(i, 2)) / W(i, 3)) .^ 2); end
    end
end

function [S, want] = scenarios()
% Columns: bpm, sqi, valid, flat, leadOff. One row per 0.1 s, 20 s
    t = (0:199)' / 10; o = ones(200, 1); z = 0 * o; off = t >= 5 & t < 10;
    S = {[75 + 70 * (t >= 5), 92 * o, o, z, z], ...
         [75 + 115 * (t >= 8), 92 - 52 * (t >= 5), o, z, z], ...
         [75 + 75 * (t >= 10), 92 * o, ~off, off, off], ...
         [75 * o, 92 * o, ~off, off, off], ...
         [75 + 95 * (t >= 5 & t < 8), 92 * o, o, z, z], ...
         [75 * o, 92 * o, t < 5, t >= 5, z]};
    want.documented = {[0 2], [0 1], [0 3], [0 3 2 0], [0 2 0], [0 3]};
    want.proposed   = {[0 2], [0 1 2], [0 3 2], [0 3 0], [0 2], [0 2]};
end

function s = runSupervisor(u, mode)
    e = ECGCoreEngine(360); e.SupervisorMode = mode; s = [];
    for k = 1:size(u, 1)
        c = e.evaluateSafetySupervisor(u(k, 1), u(k, 2), logical(u(k, 3)), logical(u(k, 4)), logical(u(k, 5)));
        if isempty(s) || s(end) ~= c, s(end + 1) = c; end
    end
end
