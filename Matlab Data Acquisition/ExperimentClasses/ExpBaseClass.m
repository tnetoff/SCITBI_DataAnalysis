classdef ExpBaseClass < handle
    %class for non-RT experiments, stim/record w/ NIDAQ
    properties
        expDate
        expNum
        channels
        blanking = true;
        blankLength = 0.1;
        measurementLength = 60;
        data
    end
    properties (Constant)
        triggerVoltage = 5; %logic level for stimulator
        
    end
    properties (Transient)
        saveDir %save directory
        filename
        session
        rate = 10000;
        numBaseline = 0;
        singleTriggerLength = .15;
        singleTriggerDelay = 0.05;
        numIn
        numOut
    end
    
    methods (Static)
        function obj = ExpBaseClass(expNum) %Constructor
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
            %define obj.filename in subclass constructor
            if(obj.saveDir)
                mkdir(obj.saveDir)
                save(strcat(obj.saveDir,'\',obj.filename),'obj')
            else
                disp('Object has been loaded from storage. Create new experiment object to collect and save more data')
            end
        end
        function changeRate(obj,newRate)
            obj.session.Rate = newRate;
            obj.rate = newRate;
        end
        function baselineRec(obj, tSpan)
            %tSpan in seconds
            %Queue output and take recording           
            N = tSpan*obj.rate;
            output = zeros(N,obj.numOut);
            queueOutputData(obj.session,output); %length of queued output data determines length of recording
            [dataIn,time] = obj.session.startForeground;
            
            %Store data
            obj.numBaseline = obj.numBaseline + 1;
            obj.data.baseline(obj.numBaseline).LFP = dataIn(:,1);
            obj.data.baseline(obj.numBaseline).time = time;
            obj.data.baseline(obj.numBaseline).rate = obj.rate;
            figure,plot(time,dataIn(:,1))          
        end
        function singleTrigger(obj,varargin)
            %single trigger pulse, record response to optimize electrode
            %placement and stim settings
            
            %set time after pulse to record
            if(nargin > 1)
                tSpan = varargin{1};
            else
                tSpan = obj.singleTriggerLength;
            end
            output = zeros((tSpan + obj.singleTriggerDelay)*obj.rate,obj.numOut);
            output(obj.singleTriggerDelay*obj.rate,1) = obj.triggerVoltage; %fix indexing
            queueOutputData(obj.session,output);
            [dataIn,time] = obj.session.startForeground;
%             varargout{1} = dataIn;
%             varargout{2} = time;
            figure
            plot(time,dataIn(:,1))
            
        end
        function blankingTest(obj,freq)
            [output,blankingVec] = obj.generateOutput(freq);
            queueOutputData(obj.session,output);
            [dataIn,time] = obj.session.startForeground;
            blankedLFP = dataIn(:,1).*blankingVec;
            figure,plot(time,dataIn(:,1),time,blankedLFP);
        end
        function [stimTrigger,blankingVec] = generateOutput(obj,stimFreq)
            stimTrigger = zeros(obj.measurementLength*obj.rate,obj.numOut);
            blankingVec = ones(length(stimTrigger),1);
            if(stimFreq ~= 0)
                
            i = 1;
            if(obj.blanking)
                while(i < length(stimTrigger)) %generate stim triggers and blank out artifacts/EPs
                    stimTrigger(i) = obj.triggerVoltage;
                    if(i+round(obj.blankLength*obj.rate) < length(blankingVec))
                        blankingVec(i:i+round(obj.blankLength*obj.rate)) = 0;
                    else
                        blankingVec(i:end) = 0;
                    end
                    i = i + round(obj.rate/stimFreq);
                end
            else
                while(i < length(stimTrigger)) %no blanking
                    stimTrigger(i) = obj.triggerVoltage;
                    i = i + round(obj.rate/stimFreq);
                end
            end
            end
        end
        function delete(obj)
            %makes sure to properly end session. Called when object is
            %deleted/cleared
            release(obj.session);
        end
    end
end