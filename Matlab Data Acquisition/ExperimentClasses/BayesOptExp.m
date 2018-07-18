%Class for optimizing stimulation parameters with BayesOpt using chosen
%objective function. Interleaves "brute-force" exploration measurements
%with BO measurements for comparison

%Optimized variables can be continuous or use a discretized space
%Discretization not fully implemented, variables must be 'frequency' and
%'pulseWidth', in that order

%TO DO
%background acquisition
%downsample for storage
%discretize

classdef BayesOptExp < ExpBaseClass
    properties
        numVars
        numBayesOptSamples = 16;
        numBruteForceSamples = 16;
        numFreqs = 10;
        numPWs = 10;
        freqVec
        PWVec
        bruteForcePoints
        bruteForceShuffle
        biomarker
        optimizedVars
        bounds
        transforms
        numSeedPoints = 4;
        bayesGain = 10e5; % matlab bayesopt doesn't work well with very small quantities
        acqFunNum = 3; %acqFunNum, 1-3, chooses between these options:1='expected-improvement',2='probability-of-improvement',3='lower-confidence-bound'
    end
    properties (Transient)
        interleaveIndex
        acqFuns = {'expected-improvement','probability-of-improvement','lower-confidence-bound'};
        numBayes = 0;
        numSzrTrials = 0;
        isDiscrete
    end
    properties(Constant)
        optimizableVars  = {'frequency','pulseWidth','amplitude'}; %useable names for optimizable variables
    end
    methods (Static)
        function obj = BayesOptExp(expNum,vars,bounds,transforms) %Constructor
            %vars is cell array of strings containing names of stimulation
            %variables to optimize. Bounds is cell array of vectors
            %containing bounds for each variables. Transforms is cell
            %array of strings, 'log' or 'none'
            obj = obj@ExpBaseClass(expNum);
            obj.filename = strcat('BayesOptExp-',num2str(expNum));
            
            obj.numVars = length(vars);
            for i = 1:obj.numVars
                varNameCheck = 0;
                for j = 1:length(obj.optimizableVars)
                    if(strcmp(obj.optimizableVars{j},vars{i}))
                        varNameCheck = 1;
                    end
                end
                if(~varNameCheck)
                    fprintf(2,'Invalid variable name, try again')
                    obj.delete
                    continue
                end
            end
            
            obj.optimizedVars = vars;
            obj.bounds = bounds;
            obj.transforms = transforms;
        end
    end
    methods
        function pwrMeas = measurePowerInterleave(obj,stimParams)
            %Takes a measurement at input frequency and displays other
            %parameters to be set. Then takes interleaved brute force
            %measurement from shuffled brute-force points
            
            disp('Bayes/Brute Force Interleave')
            
            %BayesOpt measurement
            recCheck = false;
            [bayesOutput,blankingVec] = obj.generateOutput(stimParams.frequency);
            while(~recCheck)
                disp('Bayes Measurement')
                for i = 1:obj.numVars
                    disp(strcat(stimParams.Properties.VariableNames{1,i},' = ',num2str(stimParams{1,i})))
                end
                input('Enter anything to proceed')
                queueOutputData(obj.session,bayesOutput);
                [dataIn,time] = obj.session.startForeground;
                blankedLFP = dataIn(:,1).*blankingVec;
                pwrMeas = var(blankedLFP(blankedLFP~=0)) * obj.bayesGain;
                figure,plot(time,dataIn(:,1),time,blankedLFP);
                recCheck = input('Is this measurement ok? 1 = yes, 0 = no');
            end
            obj.data.bayes(obj.numBayes).bayesLFP(:,obj.interleaveIndex) = dataIn(:,1);
            obj.data.bayes(obj.numBayes).bayesBlankedLFP(:,obj.interleaveIndex) = blankedLFP;
            
            %Brute force measurement
            recCheck = false;
            freqIndex = find(strcmp(obj.optimizedVars,'frequency'));
            point = obj.bruteForcePoints{obj.bruteForceShuffle(obj.interleaveIndex)};
            [bruteForceOutput,blankingVec] = obj.generateOutput(point(freqIndex));
            while(~recCheck)
                disp('Brute Force Measurement')
                for i = 1:obj.numVars
                    disp(strcat(stimParams.Properties.VariableNames{1,i},' = ',num2str(point(i))))
                end
                input('Enter anything to proceed')
                queueOutputData(obj.session,bruteForceOutput);
                [dataIn,time] = obj.session.startForeground;
                blankedLFP = dataIn(:,1).*blankingVec;
                obj.data.bayes(obj.numBayes).bruteForcePower(obj.interleaveIndex) = var(blankedLFP(blankedLFP~=0)) * obj.bayesGain;
                figure,plot(time,dataIn(:,1),time,dataIn(:,1).*blankingVec);
                recCheck = input('Is this measurement ok? 1 = yes, 0 = no');
            end
            obj.data.bayes(obj.numBayes).bruteForceLFP(:,obj.interleaveIndex) = dataIn(:,1);
            obj.data.bayes(obj.numBayes).bruteForceBlankedLFP(:,obj.interleaveIndex) = blankedLFP;
            obj.interleaveIndex = obj.interleaveIndex + 1;
        end
        function marker = measureMarker(obj,stimParams)
            %Takes a measurement at input frequency and displays other
            %parameters to be set. Then takes interleaved brute force
            %measurement from shuffled brute-force points
            
            %map integers to discretized space if necessary
            %discrete methods not generalized to other parameters or orders
            if(obj.isDiscrete)
                stimParams{1,1} = obj.freqVec(stimParams{1,1});
                stimParams{1,2} = obj.PWVec(stimParams{1,2});
            end
            %BayesOpt measurement
            recCheck = false;
            [stimVec,blankingVec] = obj.generateOutput(stimParams.frequency);
            while(~recCheck)
                disp('Bayes Measurement')
                for i = 1:obj.numVars
                    disp(strcat(stimParams.Properties.VariableNames{1,i},' = ',num2str(stimParams{1,i})))
                end
                input('Enter anything to proceed')
                queueOutputData(obj.session,stimVec);
                [dataIn,time] = obj.session.startForeground;
                blankedLFP = dataIn(:,1).*blankingVec;
                [tempSubLFP,template] = obj.templateSubtraction(dataIn(:,1),find(stimVec));
                switch obj.biomarker
                    case 'blankedPower'
                        marker = var(blankedLFP(blankedLFP~=0)) * obj.bayesGain;
                        obj.data.bayes(obj.numBayes).bayesBlankedLFP(:,obj.interleaveIndex) = blankedLFP;
%                     case 'evokedPower'
                        
%                         marker = var(template);
%                         obj.data.bayes(obj.numBayes).tempSubLFP(:,obj.interleaveIndex) = tempSubLFP;
%                         obj.data.bayes(obj.numBayes).template(:,obj.interleaveIndex) = template;
                    case 'nonEvokedPower'
                        marker = var(tempSubLFP);
                        obj.data.bayes(obj.numBayes).tempSubLFP(:,obj.interleaveIndex) = tempSubLFP;
                        obj.data.bayes(obj.numBayes).template(:,obj.interleaveIndex) = template;
                end
                figure,plot(time,dataIn(:,1),time,tempSubLFP);
                recCheck = input('Is this measurement ok? 1 = yes, 0 = no');
            end
            obj.data.bayes(obj.numBayes).bayesLFP(:,obj.interleaveIndex) = dataIn(:,1);
            obj.data.bayes(obj.numBayes).bayesStim(:,obj.interleaveIndex) = stimVec;

            obj.interleaveIndex = obj.interleaveIndex + 1;
        end
        function [tempSubLFP, template] = templateSubtraction(obj,LFP,stimIndex)
            numEPs = length(stimIndex);
            lengthEP = obj.blankLength*obj.rate;
            EPs = zeros(numEPs,lengthEP);
            
            for i = 1:numEPs
                if(stimIndex(i)+ lengthEP - 1 < length(LFP))
                    EPs(i,:) = LFP(stimIndex(i):stimIndex(i) + lengthEP - 1);
                else
                    numEPs = numEPs - 1;
                    EPs(end,:) = [];
                end
            end
            
            template = mean(EPs)';
            
            tempSubLFP = LFP;
            for i = 1:numEPs
                
                tempSubLFP(stimIndex(i):stimIndex(i) + lengthEP - 1) = tempSubLFP(stimIndex(i):stimIndex(i) + lengthEP - 1) - template;
                
            end
        end
        function seedTable = generateSeedPoints(obj)
            %generates table of seed points, need more general method
            %as written only works for nSeeds = 2^d, for d = 2,3
            middle = zeros(obj.numVars,1);
            step = zeros(obj.numVars,1);
            varPoints = zeros(2,obj.numVars);
            if(obj.numSeedPoints == 2^obj.numVars)
                seedPoints = zeros(obj.numSeedPoints,obj.numVars);
                
                %seed points for each var are at (middle of bounds) +/-
                %(distance from middle to bounds)/2
                for i = 1:obj.numVars
                    
                    if(strcmp(obj.transforms{i},'log')) %log transform bounds if necessary
                        transformedBounds = log(obj.bounds{i});
                    else
                        transformedBounds = obj.bounds{i};
                    end
                    
                    middle(i) = (transformedBounds(1) + transformedBounds(2))/2;
                    step(i) = abs(transformedBounds(2) - middle(i))/2;
                    varPoints(1,i) = middle(i) - step(i);
                    varPoints(2,i) = middle(i) + step(i);
                    if(strcmp(obj.transforms{i},'log'))
                        varPoints(:,i) = exp(varPoints(:,i));
                    end
                end
                if(obj.numVars == 1)
                    seedPoints = [varPoints(1),varPoints(2)];
                    seedTable = table(seedPoints);
                elseif(obj.numVars == 2)
                    [X,Y] = ndgrid(varPoints(:,1),varPoints(:,2));
                    for i = 1:numel(X)
                        seedPoints(i,1) = X(i);
                        seedPoints(i,2) = Y(i);
                    end
                    %convert to table
                    seedTable = table(seedPoints(:,1),seedPoints(:,2));
                elseif(obj.numVars == 3)
                    [X,Y,Z] = ndgrid(varPoints(:,1),varPoints(:,2),varPoints(:,3));
                    for i = 1:numel(X)
                        seedPoints(i,1) = X(i);
                        seedPoints(i,2) = Y(i);
                        seedPoints(i,3) = Z(i);
                    end
                    seedTable = table(seedPoints(:,1),seedPoints(:,2),seedPoints(:,3));
                end
                
            else
                disp('Can''t generate correct number of seed points, input points manually\n')
                %not implemented
            end
            
        end
        function generateBruteForcePoints(obj)
            if(obj.numVars == 1)
                obj.bruteForcePoints = linspace(obj.bounds(1),obj.bounds(2),obj.numBruteForceSamples);
            elseif(obj.numVars == 2)
                % In 2D, need square number for this method
                if(round(sqrt(obj.numBruteForceSamples)) == sqrt(obj.numBruteForceSamples))
                    sideLength = sqrt(obj.numBruteForceSamples);
                    bounds1 = obj.bounds{1};
                    bounds2 = obj.bounds{2};
                    [X,Y] = meshgrid(linspace(bounds1(1),bounds1(2),sideLength),linspace(bounds2(1),bounds2(2),sideLength));
                    obj.bruteForcePoints = cell(obj.numBruteForceSamples,1);
                    for i = 1:numel(X)
                        obj.bruteForcePoints(i) = {[X(i),Y(i)]};
                    end
                else
                    fprintf(2,'Set numBruteForceSamples to square number')
                    obj.bruteForcePoints = -1;
                    return
                end
            elseif(obj.numVars == 3)
                % In 3D, need cubic number
                if(round(nthroot(obj.numBruteForceSamples),3) == nthroot(obj.numBruteForceSamples,3))
                    sideLength = nthroot(obj.numBruteForceSamples,3);
                    bounds1 = obj.bounds{1};
                    bounds2 = obj.bounds{2};
                    bounds3 = obj.bounds{3};
                    [X,Y,Z] = meshgrid(linspace(bounds1(1),bounds1(2),sideLength),linspace(bounds2(1),bounds2(2),sideLength),linspace(bounds3(1),bounds3(2),sideLength));
                    for i = 1:numel(X)
                        obj.bruteForcePoints(obj.numBayes,i) = {X(i),Y(i),Z(i)};
                    end
                end
            end
            obj.bruteForceShuffle = randperm(obj.numBruteForceSamples);
        end
        function szrTrial(obj,freq,label)
            %label is a string, 'bayes', 'bruteForce', or 'noStim'
            [szrTrialOutput, ~] = obj.generateOutput(freq);
            input('Set stimulator to desired settings')
            queueOutputData(obj.session,szrTrialOutput);
            [dataIn,time] = obj.session.startForeground;
            obj.numSzrTrials = obj.numSzrTrials + 1;
            obj.data.szrTrial(obj.numSzrTrials).LFP = dataIn(:,1);
            obj.data.szrTrial(obj.numSzrTrials).stim = szrTrialOutput;
            obj.data.szrTrial(obj.numSzrTrials).time = time;
            obj.data.szrTrial(obj.numSzrTrials).label = label;
            
            plot(time,dataIn(:,1))
        end
        function bayesOpt(obj)
            obj.numBayes = obj.numBayes + 1; %for indexing data structure
            obj.isDiscrete = false;
            obj.data.bayes(obj.numBayes).biomarker = obj.biomarker;
            %generate vector of optimizable variables
            varVec = optimizableVariable(obj.optimizedVars{1},obj.bounds{1},'Transform',obj.transforms{1});
            for i = 2:obj.numVars
                varVec(end+1) = optimizableVariable(obj.optimizedVars{i},obj.bounds{i},'Transform',obj.transforms{i}); %#ok<AGROW>
            end
            
            optFun = @(x)obj.measureMarker(x);
            seedTable = obj.generateSeedPoints; %initial BO points
            obj.interleaveIndex = 1;
            results = bayesopt(optFun,varVec,'AcquisitionFunctionName',obj.acqFuns{obj.acqFunNum},'MaxObjectiveEvaluations',obj.numBayesOptSamples,'NumSeedPoints',obj.numSeedPoints,'InitialX',seedTable);
            obj.data.bayes(obj.numBayes).results = results;
            obj.data.bayes(obj.numBayes).bayesGain = obj.bayesGain;
        end
        function bayesOptDiscrete(obj)
            obj.numBayes = obj.numBayes + 1; %for indexing data structure
            obj.isDiscrete = true;
            obj.data.bayes(obj.numBayes).biomarker = obj.biomarker;
            obj.data.bayes(obj.numBayes).freqVec = obj.freqVec;
            obj.data.bayes(obj.numBayes).PWVec = obj.PWVec;
            
            %break out bounds and generate vector of values for integer
            %mapping
            for i = 1:obj.numVars
                bounds = obj.bounds{i}; %store in temporary vector
                switch obj.optimizedVars{i}                    
                    case 'frequency'
                        obj.freqVec = logspace(log10(bounds(1)),log10(bounds(2)),obj.numFreqs);
                    case 'pulseWidth'
                        obj.PWVec = linspace(bounds(1),bounds(2),obj.numPWs);
                end                       
                
            end
            
            %generate optimizable variables
            frequency = optimizableVariable(obj.optimizedVars{1},[1 obj.numFreqs],'Transform','log','Type','integer');
            pulseWidth = optimizableVariable(obj.optimizedVars{2},[1 obj.numPWs],'Type','integer');

            
            optFun = @(x)obj.measureMarker(x);
            
            %seed points method not implemented for discrete
%             seedTable = obj.generateSeedPoints; %initial BO points

            obj.interleaveIndex = 1;
%             results = bayesopt(optFun,[frequency pulseWidth],'AcquisitionFunctionName',obj.acqFuns{obj.acqFunNum},'MaxObjectiveEvaluations',obj.numBayesOptSamples,'NumSeedPoints',obj.numSeedPoints,'InitialX',seedTable);
results = bayesopt(optFun,[frequency pulseWidth],'AcquisitionFunctionName',obj.acqFuns{obj.acqFunNum},'MaxObjectiveEvaluations',obj.numBayesOptSamples);
            obj.data.bayes(obj.numBayes).results = results;
            obj.data.bayes(obj.numBayes).bayesGain = obj.bayesGain;
        end
        function bayesOptInterleave(obj)
            obj.numBayes = obj.numBayes + 1; %for indexing data structure
            obj.isDiscrete = false;
            %generate vector of optimizable variables
            varVec = optimizableVariable(obj.optimizedVars{1},obj.bounds{1},'Transform',obj.transforms{1});
            for i = 2:obj.numVars
                varVec(end+1) = optimizableVariable(obj.optimizedVars{i},obj.bounds{i},'Transform',obj.transforms{i}); %#ok<AGROW>
            end
            
            optFun = @(x)obj.measurePowerInterleave(x);
            seedTable = obj.generateSeedPoints; %initial BO points
            obj.generateBruteForcePoints %store BF points as property, access from measurement method
            obj.interleaveIndex = 1;
            results = bayesopt(optFun,varVec,'AcquisitionFunctionName',obj.acqFuns{obj.acqFunNum},'MaxObjectiveEvaluations',obj.numBayesOptSamples,'NumSeedPoints',obj.numSeedPoints,'InitialX',seedTable);
            obj.data.bayes(obj.numBayes).results = results;
            obj.data.bayes(obj.numBayes).bayesGain = obj.bayesGain;
            
            [~, sortIndex] = sort(obj.bruteForceShuffle);
            obj.data.bayes(obj.numBayes).bruteForcePower = obj.data.bayes(obj.numBayes).bruteForcePower(sortIndex);
            obj.data.bayes(obj.numBayes).bruteForcePoints = obj.bruteForcePoints;
            if(obj.numVars == 2)
                figure
                obj.plotBruteForceResults2D(obj.data.bayes(obj.numBayes).bruteForcePoints,obj.data.bayes(obj.numBayes).bruteForcePower);
            end
        end
        function plotBruteForceResults2D(obj,points,power)
            %only works with grid points
            pts = zeros(obj.numBruteForceSamples,obj.numVars); %store points extract from cell "points"
            for i = 1:obj.numBruteForceSamples
                pts(i,:) = points{i};
            end
            d1 = unique(pts(:,1));
            d2 = unique(pts(:,2));
            sidelength = length(d1);
            pwrMat = zeros(sidelength);
            for i = 1:sidelength
                pwrMat(i,:) = power(1:sidelength);
                power(1:sidelength) = [];
            end
            surf(d1,d2,pwrMat)
        end
    end
end