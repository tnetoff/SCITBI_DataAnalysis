%% Vars for 2D
expNum = 1;
vars = {'frequency','pulseWidth'};
bounds = {[.5,5],[.1,.5]};
transforms = {'log','none'};

%% Set up 2D exp
ex = BayesOptExp(expNum,vars,bounds,transforms);
ex.measurementLength = .5;
%% Vars for 3D
expNum = 1;
vars = {'frequency','pulseWidth','amplitude'};
bounds = {[.5,5],[.1,.5],};
transforms = {'log','none'};