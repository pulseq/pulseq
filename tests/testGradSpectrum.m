%!test %%% on Octave run with oruntests() %%%
%! testGradSpectrum
function tests = testGradSpectrum
    try
        mr.opts();
    catch
        addpath(genpath(fullfile(fileparts(mfilename('fullpath')), '..', 'matlab')));
    end
    if exist('functiontests')
        tests = functiontests(localfunctions);
    else
        lf = localfunctions();
        testCase = makeOctaveTestCase();
        for i = 1:length(lf)
            f = lf{i};
            name = func2str(f);
            if length(name) > 3 && strcmp(name(1:4), 'test')
                f(testCase);
                fprintf('Test function %s completed successfully\n', name);
            end
        end
    end
end

function test_missing_axes_and_combined_response(testCase)
    % Exercise every single-axis and two-axis combination, as well as all
    % three axes. Identical gradients make the axis and RSS checks exact.
    channels = 'xyz';
    for mask = 1:7
        seq = mr.Sequence();
        grads = {};
        active = logical(bitget(mask, 1:3));
        for i = 1:3
            if active(i)
                grads{end+1} = makeTestGradient(channels(i)); %#ok<AGROW>
            end
        end
        seq.addBlock(grads{:});
        [r, rax, f] = seq.gradSpectrum([], 1000, false);

        testCase.verifyEqual(size(rax), [3 numel(f)]);
        testCase.verifyEqual(size(r), size(f));
        testCase.verifyTrue(all(isfinite(rax(:))));
        testCase.verifyGreaterThan(max(r), 0);
        for i = 1:3
            if active(i)
                testCase.verifyTrue(max(abs(rax(i,:) - rax(find(active, 1),:))) < 1e-8 * max(r));
            else
                testCase.verifyEqual(rax(i,:), zeros(size(f)));
            end
        end
        testCase.verifyTrue(max(abs(r - sqrt(sum(rax.^2, 1)))) < 1e-10 * max(r));
    end
end

function test_different_axis_amplitudes(testCase)
    seq = mr.Sequence();
    gx = makeTestGradient('x');
    gy = mr.scaleGrad(makeTestGradient('y'), 2);
    gz = mr.scaleGrad(makeTestGradient('z'), -0.5);
    seq.addBlock(gx, gy, gz);
    [r, rax] = seq.gradSpectrum([], 1000, false);
    scale = max(rax(1,:));
    testCase.verifyGreaterThan(scale, 0);
    testCase.verifyTrue(max(abs(rax(2,:) - 2*rax(1,:))) < 1e-10 * scale);
    testCase.verifyTrue(max(abs(rax(3,:) - 0.5*rax(1,:))) < 1e-10 * scale);
    testCase.verifyTrue(max(abs(r - sqrt(5.25)*rax(1,:))) < 1e-10 * scale);
end

function test_short_spectrum_and_frequency_cutoff(testCase)
    seq = mr.Sequence();
    seq.addBlock(makeTestGradient('x'));
    [r, rax, f] = seq.gradSpectrum([], 1000, false);
    dt = seq.sys.gradRasterTime;
    expectedF = (0:floor(1000 * 5000 * 3 * dt)) / (5000 * 3 * dt);
    testCase.verifyEqual(f, expectedF, 'AbsTol', 1e-10);

    t = ((1:round(2e-3/dt)) - 0.5) * dt;
    samples = genGradientSamples(t);
    segment = [samples zeros(1, 15000 - numel(samples))];
    segment = segment - mean(segment);
    expected = abs(fft(segment));
    expected = expected(1:numel(f));
    testCase.verifyTrue(max(abs(rax(1,:) - expected)) < 1e-10 * max(expected));
    testCase.verifyTrue(max(abs(r - rax(1,:))) < 1e-10 * max(r));

    [r0, rax0, f0] = seq.gradSpectrum([], 0, false);
    testCase.verifyEqual(f0, 0);
    testCase.verifyEqual(size(rax0), [3 1]);
    testCase.verifyTrue(abs(r0) < 1e-10 * max(r));
    [~, ~, fWide] = seq.gradSpectrum([], 1e9, false);
    testCase.verifyEqual(numel(fWide), 2500);
end

function test_overlapping_window_spectrum(testCase)
    seq = mr.Sequence();
    seq.addBlock(makeTestGradient('z'));
    seq.addBlock(mr.makeDelay(53e-3));
    seq.addBlock(makeTestGradient('z'));
    [r, rax, f] = seq.gradSpectrum([], 1000, false);

    dt = seq.sys.gradRasterTime;
    t = ((1:round(57e-3/dt)) - 0.5) * dt;
    samples = genGradientSamples(t) + genGradientSamples(t - 55e-3);
    samples(end+1:10000) = 0;
    starts = [1 2501 5001];
    window = 0.5 * (1 - cos(2*pi*(1:5000)/5000));
    power = zeros(1, numel(f));
    for start = starts
        segment = [samples(start:start+4999) zeros(1, 10000)];
        segment = segment - mean(segment);
        segment(1:5000) = segment(1:5000) .* window;
        spectrum = abs(fft(segment));
        power = power + spectrum(1:numel(f)).^2;
    end
    expected = sqrt(power / numel(starts));
    testCase.verifyGreaterThan(max(expected), 0);
    testCase.verifyTrue(max(abs(rax(3,:) - expected)) < 1e-10 * max(expected));
    testCase.verifyEqual(rax(1:2,:), zeros(2, numel(f)));
    testCase.verifyTrue(max(abs(r - rax(3,:))) < 1e-10 * max(r));
end

function test_empty_gradient_sequence_errors(testCase)
    seq = mr.Sequence();
    verifyEmptySequenceError(testCase, seq);
    seq.addBlock(mr.makeDelay(1e-3));
    verifyEmptySequenceError(testCase, seq);
end

function test_plot_defaults_and_forbidden_bands(testCase)
    seq = mr.Sequence();
    seq.addBlock(makeTestGradient('x'));
    oldVisibility = get(0, 'DefaultFigureVisible');
    oldFigures = findall(0, 'Type', 'figure');
    cleanup = onCleanup(@() restoreFigures(oldVisibility, oldFigures)); %#ok<NASGU>
    set(0, 'DefaultFigureVisible', 'off');

    [expectedR, expectedAx, expectedF] = seq.gradSpectrum([], 3000, false);
    testCase.verifyEqual(numel(findall(0, 'Type', 'figure')), numel(oldFigures));
    [r, rax, f] = seq.gradSpectrum();
    testCase.verifyEqual(r, expectedR);
    testCase.verifyEqual(rax, expectedAx);
    testCase.verifyEqual(f, expectedF);
    testCase.verifyEqual(numel(findall(0, 'Type', 'figure')), numel(oldFigures) + 1);

    bands = struct('freq', {400, 0, 800}, 'bw', {100, 50, 200});
    [r, rax, f] = seq.gradSpectrum(bands, 1000, true);
    ax = findall(gcf, 'Type', 'axes', 'Tag', '');
    ax = ax(1);
    testCase.verifyEqual(numel(get(ax, 'Children')), 10); % 4 spectra + 2 x 3 band markers
    verifyBandMarkers(testCase, ax, [350 400 450 700 800 900]);
    [rNoPlot, axNoPlot, fNoPlot] = seq.gradSpectrum(bands, 1000, false);
    testCase.verifyEqual(r, rNoPlot);
    testCase.verifyEqual(rax, axNoPlot);
    testCase.verifyEqual(f, fNoPlot);
end

function test_siemens_asc_bands(testCase)
    seq = mr.Sequence();
    seq.addBlock(makeTestGradient('y'));
    path = [tempname '.asc'];
    oldVisibility = get(0, 'DefaultFigureVisible');
    oldFigures = findall(0, 'Type', 'figure');
    cleanup = onCleanup(@() cleanupAsc(path, oldVisibility, oldFigures)); %#ok<NASGU>
    fid = fopen(path, 'w');
    testCase.verifyTrue(fid >= 0);
    fprintf(fid, 'asGPAParameters[0].sGCParameters.aflAcousticResonanceFrequency[0] = 400\n');
    fprintf(fid, 'asGPAParameters[0].sGCParameters.aflAcousticResonanceBandwidth[0] = 100\n');
    fprintf(fid, 'asGPAParameters[0].sGCParameters.aflAcousticResonanceFrequency[1] = 0\n');
    fprintf(fid, 'asGPAParameters[0].sGCParameters.aflAcousticResonanceBandwidth[1] = 50\n');
    fclose(fid);
    set(0, 'DefaultFigureVisible', 'off');
    [r, rax, f] = seq.gradSpectrum(path, 1000, true);
    ax = findall(gcf, 'Type', 'axes', 'Tag', '');
    testCase.verifyEqual(numel(get(ax(1), 'Children')), 7);
    verifyBandMarkers(testCase, ax(1), [350 400 450]);
    [rStruct, axStruct, fStruct] = seq.gradSpectrum(struct('freq', 400, 'bw', 100), 1000, false);
    testCase.verifyEqual(r, rStruct);
    testCase.verifyEqual(rax, axStruct);
    testCase.verifyEqual(f, fStruct);
end

function grad = makeTestGradient(channel)
    grad = mr.makeTrapezoid(channel, 'amplitude', 100000, ...
        'riseTime', 0.5e-3, 'flatTime', 1e-3, 'fallTime', 0.5e-3);
end

function samples = genGradientSamples(t)
    samples = 100000 * max(0, min(min(t / 0.5e-3, 1), (2e-3 - t) / 0.5e-3));
end

function verifyEmptySequenceError(testCase, seq)
    caught = false;
    try
        seq.gradSpectrum([], 1000, false);
    catch err
        caught = ~isempty(strfind(err.message, 'Empty sequence passed to gradSpectrum()')); %#ok<STREMP>
    end
    testCase.verifyTrue(caught, 'Expected the empty gradient sequence error.');
end

function verifyBandMarkers(testCase, ax, frequencies)
    children = get(ax, 'Children');
    found = [];
    for i = 1:numel(children)
        h = children(i);
        if isprop(h, 'Value')
            found(end+1) = get(h, 'Value'); %#ok<AGROW>
        elseif isprop(h, 'XData')
            x = get(h, 'XData');
            if numel(x) == 2 && x(1) == x(2)
                found(end+1) = x(1); %#ok<AGROW>
            end
        end
    end
    testCase.verifyEqual(sort(found), sort(frequencies));
end

function cleanupAsc(path, oldVisibility, oldFigures)
    if exist(path, 'file')
        delete(path);
    end
    restoreFigures(oldVisibility, oldFigures);
end

function restoreFigures(oldVisibility, oldFigures)
    figures = findall(0, 'Type', 'figure');
    for i = 1:numel(figures)
        if ~any(figures(i) == oldFigures)
            close(figures(i));
        end
    end
    set(0, 'DefaultFigureVisible', oldVisibility);
end