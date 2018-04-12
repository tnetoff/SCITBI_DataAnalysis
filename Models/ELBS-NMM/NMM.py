import numpy as np
import matplotlib.pyplot as plt
import scipy.signal as signal
class NMM:
    def __init__(self):
        self.i = 0 #timestep index
        self.setModelParams() #model parameters from Wendling 2000, Bio Cybernetics
        self.setRunParams() #parameters for running simulation
        
        self.LFP = np.zeros(self.N) #preallocate generated potential data
        self.LFP[0] = -0.0007716
        self.states = np.zeros((self.N,6)) #states for 6d model
        self.states[0,:] = [4.506e-5,4.885e-3,5.657e-3,4.506e-2,4.885,5.657]
        
        #construct linear portion of model for matrix operations
        self.linearMatrix = np.matrix([0,0,0,1,0,0, 0,0,0,0,1,0, 0,0,0,0,0,1, -self.a**2,0,0,-2*self.a,0,0, 0,-self.a**2,0,0,-2*self.a,0, 0,0,-self.b**2,0,0,-2*self.b])
        self.linearMatrix = self.linearMatrix.reshape(6,6)
        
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
        self.noiseSigma = .1 * np.sqrt(self.dt)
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
            
    def sigmoid(self,v):
        return 2*self.e0/(1+np.exp(self.r*(self.v0-v)))
             
    def advance(self):
        self.states[self.i+1,:] = np.asarray(self.linearMatrix*np.matrix(self.states[self.i,:]).T).T * self.dt #linear portion
        #nonlinear parts
        self.states[self.i+1,3] += self.A * self.a * self.sigmoid(self.states[self.i,1]-self.states[self.i,2]) * self.dt
        self.states[self.i+1,4] += self.A * self.a * (np.random.normal(loc=0.0,scale=self.noiseSigma) + self.C2 * self.sigmoid(self.C1 * self.states[self.i,0])) * self.dt
        self.states[self.i+1,5] += self.B * self.b * self.C4 * self.sigmoid(self.C3 * self.states[self.i,0]) * self.dt
        self.LFP[self.i+1] = self.states[self.i+1,1] - self.states[self.i+1,2]
        self.i += 1
        
    def solve(self):
        for i in range(0,self.N-1):
            self.advance()
            
    def plotLFP(self):
        plt.plot(self.LFP)
        plt.show()

    def PSD(self):
        self.f, self.Pxx = signal.welch(self.LFP,1/self.dt)
        plt.plot(self.f,100*self.Pxx/sum(self.Pxx))