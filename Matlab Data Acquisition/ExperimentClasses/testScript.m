%% Vars for 2D
expNum = 1;
vars = {'frequency','pulseWidth'};
bounds = {[.25,5],[.05,.5]};
transforms = {'log','none'};
biomarker = 'nonEvokedPower';
% biomarker = 'evokedPower';
acqFunNum = 1;  %acqFunNum, 1-3, chooses between these options:1='expected-improvement',2='probability-of-improvement',3='lower-confidence-bound'
%add code to choose exploration ratio if necessary
%% Set up 2D exp
ex = BayesOptExp(expNum,vars,bounds,transforms);
ex.acqFunNum = acqFunNum;
ex.biomarker = biomarker;
%% Vars for 3D
expNum = 1;
vars = {'frequency','pulseWidth','amplitude'};
bounds = {[.5,5],[.1,.5],[.05,.3]};
transforms = {'log','none','none'};

%%
ex = BayesOptExp(expNum,vars,bounds,transforms);