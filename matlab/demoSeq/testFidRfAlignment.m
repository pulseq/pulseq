system = mr.opts('rfRingdownTime', 20e-6, 'rfDeadTime', 100e-6, ...
                 'adcDeadTime', 20e-6);

seq=mr.Sequence(system);              % Create a new sequence object
Nx=4096;
Nrep=5;
Ndummy=4;

Nfreq=4;
Dfreq=100; % in Hz

RfDuration=0.4e-3;
AdcDuration=256e-3;

% Create non-selective pulse 
rf = mr.makeBlockPulse(pi/2,'Duration', RfDuration, 'system', system,'use','excitation');

% Define delays and ADC events
adc = mr.makeAdc(Nx,'Duration', AdcDuration, 'system', system,'delay',system.adcDeadTime);
delayTE=20e-3;
delayTR=1500e-3;
%
assert(delayTE>=mr.calcDuration(rf));
assert(delayTR>=mr.calcDuration(adc));
% collect some data
freqOffsets = [0];
dwellTimes = [RfDuration];
% Loop over repetitions and frequences and define sequence blocks
for i=(1-Ndummy):Nrep % we reset Ndummy to 0 below after the loop is over
    for f=0:Nfreq*2
        if (i>0)
            j=floor((f+1)/2);
            freqOffset = Dfreq*j*((-1)^(f+i));
            rf=mr.makeArbitraryRf(ones(1,round(RfDuration/1e-6)/2^(i-1)),pi/2,'dwell', 1e-6*2^(i-1),'system', system,'use','excitation','freqOffset',freqOffset); % Siemens scanner expects -freqOffset
            rf.signal = rf.signal .* exp(-1j*2*pi*freqOffset*rf.t); % modulate the RF signal to oppose the frequency offset
            
            freqOffsets(end+1)=freqOffset;
            dwellTimes(end+1) = diff(rf.t(1:2));
        end
        seq.addBlock(rf,delayTE);
        if (i>=0)
            seq.addBlock(adc,delayTR);            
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
seq.setDefinition('Name', 'rfTest');
seq.setDefinition('freqOffsets', freqOffsets);
seq.setDefinition('dwellTimes', dwellTimes);
seq.setDefinition('Nfreq', Nfreq);
seq.setDefinition('Nrep', Nrep);
seq.write('fid.seq')       % Write to pulseq file

seq.plot();