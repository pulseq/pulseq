%!test %%% on Octave run with oruntests() %%%
%! testRfUseEventIdentity
function tests = testRfUseEventIdentity
    try
        mr.opts();
    catch
        pulseqPath=fullfile(fileparts(mfilename),'..','matlab');
        addpath(genpath(pulseqPath));
    end
    if exist('functiontests')
        tests = functiontests(localfunctions);
    else
        lf=localfunctions();
        testCase=makeOctaveTestCase();
        for i=1:length(lf)
            f=lf{i};
            n=func2str(f);
            if length(n)>3 && strcmp(n(1:4),'test')
                f(testCase);
                fprintf('Test function %s completed successfully\n', n);
            end
        end
    end
end

function test_rf_use_is_part_of_event_identity(testCase)
    seq = mr.Sequence();
    rfSaturation = mr.makeSincPulse(pi/4, 'Duration', 1e-3, 'use', 'saturation');
    rfExcitation = mr.makeSincPulse(pi/4, 'Duration', 1e-3, 'use', 'excitation');

    seq.addBlock(rfSaturation);
    seq.addBlock(rfExcitation);

    testCase.verifyEqual(length(seq.rfLibrary.keys), 2);
    block1 = seq.getBlock(1);
    block2 = seq.getBlock(2);
    testCase.verifyEqual(block1.rf.use, 'saturation');
    testCase.verifyEqual(block2.rf.use, 'excitation');
    [~, tfp_excitation] = seq.waveforms_and_times();
    testCase.verifyEqual(size(tfp_excitation, 2), 1);
end

function test_set_type_rekeys_events(testCase)
    lib = mr.EventLibrary();
    data = [1 2 3 4];
    id = lib.insert(0, data, 'u');

    lib.set_type(id, 'e');

    [foundId, found] = lib.find(data, 'e');
    testCase.verifyTrue(found);
    testCase.verifyEqual(foundId, id);
    [~, found] = lib.find(data, 'u');
    testCase.verifyFalse(found);
end

function test_rf_use_survives_write_read(testCase)
    seq = mr.Sequence();
    rfSaturation = mr.makeSincPulse(pi/4, 'Duration', 1e-3, 'use', 'saturation');
    rfExcitation = mr.makeSincPulse(pi/4, 'Duration', 1e-3, 'use', 'excitation');
    seq.addBlock(rfSaturation);
    seq.addBlock(rfExcitation);

    tempFile = fullfile(tempdir, 'test_rf_use_event_identity.seq');
    seq.write(tempFile);
    seq2 = mr.Sequence();
    seq2.read(tempFile);

    testCase.verifyEqual(length(seq2.rfLibrary.keys), 2);
    block1 = seq2.getBlock(1);
    block2 = seq2.getBlock(2);
    testCase.verifyEqual(block1.rf.use, 'saturation');
    testCase.verifyEqual(block2.rf.use, 'excitation');
    [~, tfp_excitation] = seq2.waveforms_and_times();
    testCase.verifyEqual(size(tfp_excitation, 2), 1);

    if exist(tempFile, 'file')
        delete(tempFile);
    end
end
