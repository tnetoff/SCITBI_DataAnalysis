%Class for running Bayesian optimization for stimulus frequency to minimize LFP
%Power

%TODO-
% Background acquisition/plotting

classdef BayesFreqOptExp < handle
    properties
        expDate
        expNum
        channels
        blankLength = 0.025;
        freqBounds = [0.25,10];
        bayesGain = 10e6; % matlab bayesopt doesn't work well with very small quantities
        data
        version = 1.0;
        
    end
    properties (Constant)
        triggerVoltage = 5; %logic level for stimulator
        
    end
    properties (Transient)
        saveDir %save directory
        session
        ctsAcquire = false; %true when doing acquire/plot in background
        ctsAcquireLength = 1;
        ctsAcquireListen %confusing property name
        lh
        rate = 10000;
        numIn
        numOut
        freqStimMeasurePowerLength = 30;
        acqFuns = {'expected-improvement','probability-of-improvement','lower-confidence-bound'};
        numBaseline = 0;
        numFreqResponse = 0;
        numBayes = 0;
    end
    
    methods (Static)
        function obj = BayesFreqOptExp(expNum) %Constructor
            %Initialize data acquisition session
            %use distinct expNum if constructing multiple exp. objects in
            %one day to create distinct saves
            devices = daq.getDevices;
            ID = devices(1).ID; %only one device currently
            session = daq.createSession('ni');
            session.Rate = obj.rate;
            LFPch = addAnalogInputChannel(session,ID,0,'voltage'); %Input from amp
            LFPch.Range = [-1,1];
            LFPch.Name = 'LFP';
            StimInCh = addAnalogInputChannel(session,ID,1,'voltage'); %From stimulator "monitor out", record stim at 1:10
            StimInCh.Range = [-1,1];
            StimInCh.Name = 'Stim';
            StimOutCh = addAnalogOutputChannel(session,ID,0,'voltage');
            StimOutCh.Name = 'StimOut';
            obj.session = session;
            
            %Set/define structure of properties
            obj.numIn = 2; %should do these programatically
            obj.numOut = 1;
            
            obj.expNum = expNum;
            obj.expDate = date;
            obj.rate = session.Rate;
            for i = 1:length(session.Channels)%store channel properties
                obj.channels(i).Name = session.Channels(i).Name;
                obj.channels(i).ID = session.Channels(i).ID;
                obj.channels(i).Range = [session.Channels(i).Range.Min,session.Channels(i).Range.Max];
            end
            
            %Determine save directory
            defaultSaveDir = 'C:\Users\robe1521\Documents\MATLAB\Data\';
            defaultSaveDirPrompt = 'C:\\Users\\robe1521\\Documents\\MATLAB\\Data'; %double slashes to display correctly in input prompt
            
            if(input(['Default save directory is "',defaultSaveDirPrompt,'", is this ok? (1=yes/0=no):']))
                obj.saveDir = defaultSaveDir;
            else
                obj.saveDir = input('Input save directory');
            end
            obj.saveDir = strcat(obj.saveDir,obj.expDate);
        end
    end
    methods
        function saveExp(obj)
            if(obj.saveDir)
                fn = strcat('BayesFreqOpt-v',num2str(obj.version),'-ex',num2str(obj.expNum));
                mkdir(obj.saveDir)
                save(strcat(obj.saveDir,'\',fn),'obj')
            else
                disp('Object has been loaded from storage. Create new experiment object to collect and save more data')
            end
        end
        function toggleCtsAcquire(obj,state)
            if(state)
                obj.ctsAcquire = true;
                obj.ctsAcquireListen = ctsAcquireListener(obj); %only way to stop this for now is Ctrl-C
                notify(obj,'ctsAcquireOn')
            else
                obj.ctsAcquire = false;
            end
        end
        function changeRate(obj,newRate)
            obj.session.Rate = newRate;
            obj.rate = newRate;
        end
        function baselineRec(obj, tSpan,varargin)
            %tSpan in seconds
            %Queue output and take recording
            %varargin{1} = 1 during continuous acquisition
            
            N = tSpan*obj.rate;
            output = zeros(N,1);
            queueOutputData(obj.session,output); %length of queued output data determines length of recording
            [dataIn,time] = obj.session.startForeground;
            
            %Store data
            if(nargin > 2)
                plot(time,dataIn(:,1))
            else
                obj.numBaseline = obj.numBaseline + 1;
                obj.data.baseline(obj.numBaseline).LFP = dataIn(:,1);
                obj.data.baseline(obj.numBaseline).time = time;
                obj.data.baseline(obj.numBaseline).rate = obj.rate;
                figure,plot(time,dataIn(:,1))
            end
            
        end
        function varargout = singleTrigger(obj,varargin)
            %single trigger pulse, record response to optimize electrode
            %placement and voltage or trigger train for power measurement
            
            if(nargin > 1)
                tSpan = varargin{1};
            else
                tSpan = .15;
            end
            output = zeros(tSpan*obj.rate,1);
            output(1) = obj.triggerVoltage;
            queueOutputData(obj.session,output);
            [dataIn,time] = obj.session.startForeground;
            varargout{1} = dataIn;
            varargout{2} = time;
            plot(time,dataIn)
            
        end
        function freqResponse(obj,varargin)
            %specify frequencies with extra input
            
            obj.numFreqResponse = obj.numFreqResponse + 1;
            %Generate frequencies and shuffle
            if(nargin > 1)
                freqVec = varargin{1};
            else
                freqVec = logspace(log10(obj.freqBounds(1)),log10(obj.freqBounds(2)),10);
            end
            freqVec = freqVec(randperm(length(freqVec)));
            obj.data.freqResp(obj.numFreqResponse).freqs = freqVec;
            obj.data.freqResp(obj.numFreqResponse).rate = obj.rate;
            for i = 1:length(freqVec)
                freqData = obj.freqStimMeasurePower(freqVec(i));
                disp("Power = "),freqData.power
                obj.data.freqResp(obj.numFreqResponse).power(i) = freqData.power;
                obj.data.freqResp(obj.numFreqResponse).LFP(i) = {freqData.LFP};
                obj.data.freqResp(obj.numFreqResponse).stim(i) = {freqData.stim};
                obj.data.freqResp(obj.numFreqResponse).time(i) = {freqData.time};
                
            end
            %should plot response surface
        end
        function freqData = freqStimMeasurePower(obj,freq)
            recCheck = false;
            if(istable(freq))
                disp('Bayes Mode')
                %                 [dataIn,time] = obj.singleTrigger(obj.freqStimMeasurePowerLength);
                [output,blankingVec] = obj.generateFreqOutput(freq.freq);
%                 output = [output;zeros(15*obj.rate,1)];
%                 blankingVec = [blankingVec;ones(15*obj.rate,1)];
                disp(strcat('Stimulation frequency = ',num2str(freq.freq),'Hz'))
                while(~recCheck)
                    queueOutputData(obj.session,output);
                    [dataIn,time] = obj.session.startForeground;
                    blankedLFP = dataIn(:,1).*blankingVec;
                    freqData = var(blankedLFP(blankedLFP~=0)) * obj.bayesGain;
%                     freqData = var(dataIn(end-15*obj.rate:end,1))*obj.bayesGain;
                    figure,plot(time,dataIn(:,1),time,dataIn(:,1).*blankingVec);
                    recCheck = input('Is this measurement ok? 1 = yes, 0 = no');
                end
            else
                [output,blankingVec] = obj.generateFreqOutput(freq);
                disp(strcat('Stimulation frequency = ',num2str(freq),'Hz'))
                while(~recCheck)
                    queueOutputData(obj.session,output);
                    [dataIn,time] = obj.session.startForeground;
                    freqData.LFP = dataIn(:,1);
                    freqData.blankedLFP = freqData.LFP .* blankingVec;
                    freqData.stim = dataIn(:,2);
                    freqData.time = time;
                    freqData.power = var(freqData.blankedLFP(freqData.blankedLFP ~=0));
                    figure,plot(freqData.time,freqData.LFP,freqData.time,freqData.blankedLFP)
                    recCheck = input('Is this measurement ok? 1 = yes, 0 = no');
                end
            end
            
        end
        function bayesFreqOpt(obj,acqFunNum, varargin)
            %acqFunNum, 1-3, chooses between these options:1='expected-improvement',2='probability-of-improvement',3='lower-confidence-bound'
            %use varargin to define bounds (default = [0.5,15]
            if(nargin > 2)
                obj.freqBounds = varargin{1};
            end
            obj.numBayes = obj.numBayes + 1;
            freq = optimizableVariable('freq',obj.freqBounds,'Type','real','Transform','log');
            optFun = @(x)obj.freqStimMeasurePower(x);
            results = bayesopt(optFun,freq,'AcquisitionFunctionName',obj.acqFuns{acqFunNum},'MaxObjectiveEvaluations',20);
            obj.data.bayes(obj.numBayes).results = results;
            obj.data.bayes(obj.numBayes).bayesGain = obj.bayesGain;
        end
        function [freqOut,blankingVec] = generateFreqOutput(obj,freq)
            freqOut = zeros(obj.freqStimMeasurePowerLength*obj.rate,1);
            blankingVec = ones(length(freqOut),1);
            i = 1;
            while(i < length(freqOut))
                freqOut(i) = obj.triggerVoltage;
                if(i+round(obj.blankLength*obj.rate) < length(blankingVec))
                    blankingVec(i:i+round(obj.blankLength*obj.rate)) = 0;
                else
                    blankingVec(i:end) = 0;
                end
                i = i + round(obj.rate/freq);
            end
        end
        function delete(obj)
            %makes sure to properly end session. Called when object is
            %deleted/cleared
            release(obj.session);
        end
    end
    
    
    events
        ctsAcquireOn
    end
end