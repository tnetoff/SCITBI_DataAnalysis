import numpy as np

class NMM:
    def __init__(self):
        self.t = 0 #time
        self.i = 0 #timestep index
        
        self.setModelParams() #model parameters from Wendling 2000, Bio Cybernetics
        self.setRunParams() #parameters for running simulation
        
        self.LFP = np.zeros((self.N,1)) #preallocate generated potential data
        self.states = np.zeros((self.N,6)) #states for 6d model
        
        
    def setModelParams(self):
        #Synaptic Gains
        self.A = 3.25 #exc,mV
        self.B = 22 #inh, mV
        
        #Time constants
        self.a = 100 #membrane time const, s^-1
        self.b = 50 #dendritic tree time delay, s^-1
        
        #Synaptic connection coefficients
        self.C1 = 135 
        self.C2 = 0.8 * self.C1
        self.C3 = 0.25 * self.C1
        self.C4 = self.C3
        
        #Sigmoid parameters
        self.v0 = 6 #mV
        self.e0 = 2.5 #s^-1
        self.r = 0.56 #mV
        
    def setRunParams(self):
        self.dt = 1e-3 #timestep, s
        self.tSpan = 4 #total sim time, s
        self.N = int(np.ceil(self.tSpan / self.dt)) #total number of timesteps
    
    def changeRunParams(self,param,value):
        #Automatically changes other run parameters
        if param == 'dt':
            self.dt = value
            self.N = int(np.ceil(self.tSpan / self.dt))
        elif param == 'tSpan':
            self.tSpan = value;
            self.N = int(np.ceil(self.tSpan / self.dt))
            
        
    #def advance(self):
