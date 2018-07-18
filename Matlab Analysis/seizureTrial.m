classdef seizureTrial < handle
    properties
        date
        dt
        tSpan %length in s of each trial
        tVec
        numSamples
        numEpochs
        BOparams = [0,0];
        BFparams = [0,0];
        epochData
        blankLength
        threshold
    end
    
    methods (Static)
        function obj = seizureTrial(szrData)
            %szr data is a struct array, with fields:
            % time - time vector in s
            % epochs - 1:numEpochs struct with fields
            %  ctrl - with fields "LFP", "stim" (zeros) and "order" (1-3 indicating order of trials during epoch)
            %  BO - with fields LFP, stim, and order
            %  BF - with fields LFP, stim, and order
            obj.date = input('Enter date of experiment (YYMMDD)\n');
            obj.numEpochs = length(szrData.epochs);
            obj.BOparams = input('Enter frequency (Hz) and pulse width (us) for BO optimal parameters\n');
            obj.BFparams = input('Enter frequency (Hz) and pulse width (us) for BF optimal parameters\n');
            obj.tVec = szrData.time;
            obj.dt = obj.tVec(2)-obj.tVec(1);
            obj.tSpan = length(obj.tVec)*obj.dt;
            obj.numSamples = length(obj.tVec);
            obj.epochData = szrData.epochs;
        end
    end
    methods
        function sortedEpoch = sortEpoch(obj,epoch)
            %returns data from single epoch sorted by order
            sortedEpoch(obj.epochData(epoch).ctrl.order).LFP = obj.epochData(epoch).ctrl.LFP;
            sortedEpoch(obj.epochData(epoch).ctrl.order).stim = obj.epochData(epoch).ctrl.stim;
            sortedEpoch(obj.epochData(epoch).ctrl.order).label = 'ctrl';
            sortedEpoch(obj.epochData(epoch).BO.order).LFP = obj.epochData(epoch).BO.LFP;
            sortedEpoch(obj.epochData(epoch).BO.order).stim = obj.epochData(epoch).BO.stim;
            sortedEpoch(obj.epochData(epoch).BO.order).label = 'BO';
            sortedEpoch(obj.epochData(epoch).BF.order).LFP = obj.epochData(epoch).BF.LFP;
            sortedEpoch(obj.epochData(epoch).BF.order).stim = obj.epochData(epoch).BF.stim;
            sortedEpoch(obj.epochData(epoch).BF.order).label = 'BF';
        end
        function plotEpoch(obj,epoch)
            sort = obj.sortEpoch(epoch);
            figure
            ax1 = subplot(3,1,1);
            plot(obj.tVec,sort(1).LFP)
            title(strcat('Epoch = ',num2str(epoch)));
            ylabel(sort(1).label)
            ax2 = subplot(3,1,2);
            plot(obj.tVec,sort(2).LFP);
            ylabel(sort(2).label)
            ax3 = subplot(3,1,3);
            plot(obj.tVec,sort(3).LFP);
            ylabel(sort(3).label)
            linkaxes([ax1,ax2,ax3],'y')
        end
        function calcVariance(obj)
            for i = 1:obj.numEpochs
                obj.epochData(i).ctrl.var.lumped = var(obj.epochData(i).ctrl.LFP);
                obj.epochData(i).BO.var.lumped = var(obj.epochData(i).BO.blankedLFP(obj.epochData(i).BO.blankedLFP ~= 0));
                obj.epochData(i).BF.var.lumped = var(obj.epochData(i).BF.blankedLFP(obj.epochData(i).BF.blankedLFP ~= 0));
            end
        end
        function plotVar(obj,section)
            %section = 'seizure', 'nonseizure', 'lumped'
%             varData = zeros(3,obj.numEpochs);
%             
%             
%             epochs = 1:obj.numEpochs;
%             figure,plot(epochs,varData(1,:),epochs,varData(2,:),epochs,varData(3,:))
%             legend('No Stim','BO Stim','BF Stim')
%             if(useBlanking)
%                 title('Power by Epoch (with blanking)')
%             else
%                 title('Power by Epoch (without blanking)')
%             end
%             xlabel('Epoch')
        end
        function plotVarSequential(obj)
%             %only works for consistent measurement order ctrl -> BO -> BF
%             varData = [];
%             for i = 1:obj.numEpochs
%                 varData(end+1) = obj.features(i).ctrl.var;
%                 varData(end+1) = obj.features(i).bo.var.withBlanking;
%                 varData(end+1) = obj.features(i).bf.var.withBlanking;
%             end
%             %             figure,plot(1:obj.numEpochs*3,varData)
%             figure,plot(1:3:13,varData(1:3:13),'*b',2:3:14,varData(2:3:14),'*r',3:3:15,varData(3:3:15),'*y')
%             title('LFP Power Sequential')
%             xlabel('Overall Trial Number')
%             legend('No Stim','BO Stim','BF Stim')
        end
        function blankEPs(obj,blankLength, threshold)
            obj.blankLength = blankLength;
            obj.threshold = threshold;
            for i = 1:obj.numEpochs %slightly different blankLength for different PW's
                
                %no blanking required for ctrl
                obj.epochData(i).ctrl.blankedLFP = obj.epochData(i).ctrl.LFP;
                
                %BO blanking
                boStimIndex = find(obj.epochData(i).BO.stim > threshold);
                obj.epochData(i).BO.blankedLFP = obj.epochData(i).BO.LFP;
                for j = 1:length(boStimIndex)
                    if(boStimIndex(j) + blankLength/obj.dt < obj.numSamples)
                        obj.epochData(i).BO.blankedLFP(boStimIndex(j):boStimIndex(j)+ blankLength/obj.dt) = 0;
                    else
                        obj.epochData(i).BO.blankedLFP(boStimIndex(j):end) = 0;
                    end
                end
                
                %BF blanking
                bfStimIndex = find(obj.epochData(i).BF.stim > threshold);
                obj.epochData(i).BF.blankedLFP = obj.epochData(i).BF.LFP;
                for j = 1:length(bfStimIndex)
                    if(bfStimIndex(j) + blankLength/obj.dt < obj.numSamples)
                        obj.epochData(i).BF.blankedLFP(bfStimIndex(j):bfStimIndex(j)+ blankLength/obj.dt) = 0;
                    else
                        obj.epochData(i).BF.blankedLFP(bfStimIndex(j):end) = 0;
                    end
                end
            end
        end
        function sectionData(obj)
            %plot each trial and section seizing/nonseizing times
            %example for two seizing periods: [0,10.06,128.95,160.11]
            for i = 1:obj.numEpochs
                figure
                plot(obj.tVec,obj.epochData(i).ctrl.LFP)
                title(strcat('Epoch =',num2str(i),', ctrl data'))
                times = input('Enter vector of seizure onset/offset times');
                obj.epochData(i).ctrl.szIndex = times/obj.dt + ones(size(times));
                
                figure
                plot(obj.tVec,obj.epochData(i).BO.LFP)
                title(strcat('Epoch =',num2str(i),', BO data'))
                times = input('Enter vector of seizure onset/offset times');
                obj.epochData(i).BO.szIndex = times/obj.dt + ones(size(times));
                
                figure
                plot(obj.tVec,obj.epochData(i).BF.LFP)
                title(strcat('Epoch =',num2str(i),', BF data'))
                times = input('Enter vector of seizure onset/offset times');
                obj.epochData(i).BF.szIndex = times/obj.dt + ones(size(times));
            end
        end
    end
end