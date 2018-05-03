freqBounds = [1,40];
ampBounds = [1, 9];
freq = optimizableVariable('freq',freqBounds);
amp = optimizableVariable('amp',ampBounds);
acqFun = 'lower-confidence-bound';
results = bayesopt(@nmmBayesoptInput,[freq,amp],'AcquisitionFunctionName',acqFun);