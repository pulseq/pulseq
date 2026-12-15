system = mr.opts('rfRingdownTime', 20e-6, 'rfDeadTime', 100e-6, ...
                 'adcDeadTime', 20e-6);

seq=mr.Sequence(system);              % Create a new sequence object
Nx=4096;
Nrep=5;
Ndummy=3;

Nfreq=4;
Dfreq=50; % in Hz

RfDuration=0.3e-3;
AdcDwell=4e-6*8,
AdcDuration=AdcDwell*Nx;

% Create non-selective pulse 
rf = mr.makeBlockPulse(pi/2,'Duration', RfDuration, 'system', system,'use','excitation');

% Define delays and ADC events
adc = mr.makeAdc(Nx,'Duration', AdcDuration, 'system', system,'delay',system.adcDeadTime);
delayTE=20e-3;
delayTR=5000e-3;
%
assert(delayTE>=mr.calcDuration(rf));
assert(delayTR>=mr.calcDuration(adc));
%
freqOffsets = [];
dwellTimes = [];
% cache some props
AdcDwellOrig=adc.dwell;
% Loop over repetitions and frequences and define sequence blocks
for i=(1-Ndummy):Nrep % we reset Ndummy to 0 below after the loop is over
    for f=0:Nfreq*2
        seq.addBlock(rf,delayTE);
        if (i>0)
            adc.freqOffset = Dfreq*floor((f+1)/2)*((-1)^(f+i));            
            adc.dwell = 2^(i-1) * AdcDwellOrig;
            seq.addBlock(adc,delayTR);
            freqOffsets(end+1) = adc.freqOffset;
            dwellTimes(end+1) = adc.dwell;
        else
            seq.addBlock(delayTR);
        end
        if i<=0
            break; % only one dummy
        end
    end
end

% check whether the timing of the sequence is correct
[ok, error_report]=seq.checkTiming;

if (ok)
    fprintf('Timing check passed successfully\n');
else
    fprintf('Timing check failed! Error listing follows:\n');
    fprintf([error_report{:}]);
    fprintf('\n');
end
seq.setDefinition('Name', 'adcTest');
seq.setDefinition('freqOffsets', freqOffsets);
seq.setDefinition('dwellTimes', dwellTimes);
seq.setDefinition('Nfreq', Nfreq);
seq.setDefinition('Nrep', Nrep);
seq.write('fid.seq')       % Write to pulseq file

seq.plot();