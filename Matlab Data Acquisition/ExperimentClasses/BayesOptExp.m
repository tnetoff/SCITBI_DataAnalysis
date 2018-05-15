%Class for optimizing stimulation parameters with BayesOpt using chosen
%objective function. Interleaves "brute-force" exploration measurements
%with BO measurements for comparison

%TO DO
%background acquisition
%downsample for storage
%stimulation energy penalty
%discretize
%plot brute force points
%plus acqFun, exploration ratio

classdef BayesOptExp < ExpBaseClass
    properties
        numVars
        numBayesOptSamples = 16;
        numBruteForceSamples = 16;
        bruteForcePoints
        bruteForceShuffle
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
                    fprinf(2,'Invalid variable name, try again')
                    obj.delete
                    continue
                end
            end
            
            obj.optimizedVars = vars;
            obj.bounds = bounds;
            obj.transforms = transforms;
        end
        
        function plotBruteForceResults2D(points,power)
            points = points{:};
            
        end
    end
    methods
        function freqResponse(obj,varargin) %don't use for now, rewriting to interleave freqResp measurement during bayesopt
            %specify frequencies with extra input
            
            obj.numFreqResponse = obj.numFreqResponse + 1;
            %Generate frequencies and shuffle
            if(nargin > 1)
                freqVec = varargin{1};
            else
                freqVec = logspace(log10(obj.freqBounds(1)),log10(obj.freqBounds(2)),obj.numFreqResponsePoints);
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
                figure,plot(time,dataIn(:,1),time,dataIn(:,1).*blankingVec);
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
        function bayesOptInterleave(obj)
            obj.numBayes = obj.numBayes + 1; %for indexing data structure
            
            %awkwardly generate vector of optimizable variables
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
%             obj.plotBruteForceResults2D(obj.data.bayes(obj.numBayes).bruteForcePoints,obj.data.bayes(obj.numBayes).bruteForcePower);
            end
        end
    end
end