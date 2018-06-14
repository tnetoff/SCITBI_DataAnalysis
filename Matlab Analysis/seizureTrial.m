classdef seizureTrial < handle
    properties
        date
        dt
        tSpan %length in s of each trial
        tVec
        numEpochs
        BOparams = [0,0];
        BFparams = [0,0];
        ctrlData
        boData
        bfData
        features
    end
    
    methods (Static)
        function obj = seizureTrial(ctrlStruct, boStruct, bfStruct)
            obj.date = input('Enter date of experiment (YYMMDD)\n');
            obj.numEpochs = length(ctrlStruct);
            obj.BOparams = input('Enter frequency (Hz) and pulse width (us) for BO optimal parameters\n');
            obj.BFparams = input('Enter frequency (Hz) and pulse width (us) for BF optimal parameters\n');
            obj.tVec = ctrlStruct(1).time;
            obj.dt = obj.tVec(2)-obj.tVec(1);
            obj.tSpan = length(obj.tVec)*obj.dt;
            for i = 1:obj.numEpochs
                obj.ctrlData(i).LFP = ctrlStruct(i).LFP;
                obj.boData(i).LFP = boStruct(i).LFP(:,1);
                obj.boData(i).stim = boStruct(i).LFP(:,2);
                obj.bfData(i).LFP = bfStruct(i).LFP(:,1);
                obj.bfData(i).stim = bfStruct(i).LFP(:,2);
            end
        end
    end
    methods
        function plotEpoch(obj,epochNum)
            figure
            ax1 = subplot(3,1,1);
            plot(obj.tVec,obj.ctrlData(epochNum).LFP)
            title(strcat('Epoch = ',num2str(epochNum)));
            ylabel('No Stim')
            ax2 = subplot(3,1,2);
            plot(obj.tVec,obj.boData(epochNum).LFP);
            ylabel('BO Stim')
            ax3 = subplot(3,1,3);
            plot(obj.tVec,obj.bfData(epochNum).LFP);
            linkaxes([ax1,ax2,ax3],'y')
        end
        function calcVariance(obj)
            for i = 1:obj.numEpochs
                obj.features(i).ctrl.var = var(obj.ctrlData(i).LFP);
                obj.features(i).bo.var.noBlanking = var(obj.boData(i).LFP);
                obj.features(i).bo.var.withBlanking = var(obj.boData(i).blankedLFP(obj.boData(i).blankedLFP ~= 0));
                obj.features(i).bf.var.noBlanking = var(obj.bfData(i).LFP);
                obj.features(i).bf.var.withBlanking = var(obj.bfData(i).blankedLFP(obj.bfData(i).blankedLFP ~= 0));
            end
        end
        function plotVar(obj,useBlanking)
            varData = zeros(3,obj.numEpochs);
            if(useBlanking)
                for i = 1:obj.numEpochs
                    varData(1,i) = obj.features(i).ctrl.var;
                    varData(2,i) = obj.features(i).bo.var.withBlanking;
                    varData(3,i) = obj.features(i).bf.var.withBlanking;
                end
            else
                for i = 1:obj.numEpochs
                    varData(1,i) = obj.features(i).ctrl.var;
                    varData(2,i) = obj.features(i).bo.var.noBlanking;
                    varData(3,i) = obj.features(i).bf.var.noBlanking;
                end
            end
            epochs = 1:obj.numEpochs;
            figure,plot(epochs,varData(1,:),epochs,varData(2,:),epochs,varData(3,:))
            legend('No Stim','BO Stim','BF Stim')
            if(useBlanking)
                title('Power by Epoch (with blanking)')
            else
                title('Power by Epoch (without blanking)')
            end
            xlabel('Epoch')
        end
        function plotVarSequential(obj)
            %only works for consistent measurement order ctrl -> BO -> BF
            varData = [];
            for i = 1:obj.numEpochs
               varData(end+1) = obj.features(i).ctrl.var;
               varData(end+1) = obj.features(i).bo.var.withBlanking;
               varData(end+1) = obj.features(i).bf.var.withBlanking;
            end
%             figure,plot(1:obj.numEpochs*3,varData)
            figure,plot(1:3:13,varData(1:3:13),'*b',2:3:14,varData(2:3:14),'*r',3:3:15,varData(3:3:15),'*y')
            title('LFP Power Sequential')
            xlabel('Overall Trial Number')
            legend('No Stim','BO Stim','BF Stim')
        end
        function blankEPs(obj,blankLength, threshold)
            for i = 1:obj.numEpochs %slightly different blankLength for difference PW's
                boStimIndex = find(obj.boData(i).stim > threshold);
                obj.boData(i).blankedLFP = obj.boData(i).LFP;
                for j = 1:length(boStimIndex)
                    if(boStimIndex(j) + blankLength/obj.dt < length(obj.boData(i).LFP))
                        obj.boData(i).blankedLFP(boStimIndex(j):boStimIndex(j)+ blankLength/obj.dt) = 0;
                    else
                        obj.boData(i).blankedLFP(boStimIndex(j):end) = 0;
                    end
                end
                
                bfStimIndex = find(obj.bfData(i).stim > threshold);
                obj.bfData(i).blankedLFP = obj.bfData(i).LFP;
                for j = 1:length(bfStimIndex)
                    if(bfStimIndex(j) + blankLength/obj.dt < length(obj.bfData(i).LFP))
                        obj.bfData(i).blankedLFP(bfStimIndex(j):bfStimIndex(j)+ blankLength/obj.dt) = 0;
                    else
                        obj.bfData(i).blankedLFP(bfStimIndex(j):end) = 0;
                    end
                end
            end
        end
    end
end