%% Initializing and settings
devices = daq.getDevices;
s = daq.createSession('ni');
LFPch = addAnalogInputChannel(s,'Dev1',0,'voltage'); %Input from amp
LFPch.Range = [-1,1];
LFPch.Name = 'LFP';
StimInCh = addAnalogInputChannel(s,'Dev1',1,'voltage'); %From stimulator "monitor out", record stim at 1:10
StimInCh.Range = [-1,1];
StimInCh.Name = 'StimIn';
StimOutCh = addAnalogOutputChannel(s,'Dev1',0,'voltage');
StimOutCh.Name = 'StimOut';
%% Queue and apply test stimulus
testStim = zeros(1000,1);
testStim([250,500,750]) = 5;
queueOutputData(s,testStim);
[data,time] = s.startForeground;
plot(time,data)