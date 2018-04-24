import numpy as np
import matplotlib.pyplot as plt
import scipy.signal as signal
class NMM:
    def __init__(self):
        self.i = 0 #timestep index
        self.setModelParams() #model parameters from Wendling 2000, Bio Cybernetics
        self.setRunParams() #parameters for running simulation
        self.setDBSParams()
        
        self.LFP = np.zeros(self.initN + self.N) #preallocate generated potential data
        self.states = np.zeros((self.initN + self.N,6)) #states for 6d model
        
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
        
        #input parameters
        self.noiseMean = 90
        self.noiseSigma = 1.33
        
        #Sigmoid parameters
        self.v0 = 6 #mV
        self.e0 = 2.5 #s^-1
        self.r = 0.56 #mV
        
    def setDBSParams(self):
        self.DBSamp = 10
        self.DBSfreq = 5 #Hz
        self.lengthEP = 0.125 #length of evoked potential to store (s)
        self.numSamplesEP = int(np.ceil(self.lengthEP / self.dt))
        
    def setRunParams(self):
        self.dt = 1e-3 #timestep, s
        self.tSpan = 10 #total sim time, s
        self.initRun = 0.5 #time to allow transients to settle
        self.N = int(np.ceil(self.tSpan / self.dt)) #total number of timesteps
        self.initN = int(np.ceil(self.initRun / self.dt))
        
    def collectEPs(self):
        self.numEPs = len(self.EPindex)
        self.EPmat = np.zeros((self.numSamplesEP,self.numEPs))
        for i in range(0,self.numEPs):
            self.EPmat[:,i] = self.LFP[self.EPindex[i]:(self.EPindex[i]+self.numSamplesEP)]
        self.avgEP = np.mean(self.EPmat,axis=1)
        
    def NNEI(self):
        self.collectEPs()
        self.FT = np.fft.rfft(self.EPmat,axis=0)
            
    def sigmoid(self,v):
        return 2*self.e0/(1+np.exp(self.r*(self.v0-v)))
    
    def generateDBS(self, initFlag):
        if initFlag:
            self.DBS = np.zeros(self.initN)
        else:
            tCounter = 0.0
            self.DBS = np.zeros(self.N)
            self.EPindex = []
            for i in range(0,self.N):
                tCounter += self.dt
                if(tCounter > (1/self.DBSfreq)): #time for next pulse
                    if(self.N - 1 - i > 2): #check for end of simulation
                        self.DBS[i] = self.DBSamp #first phase
                        if(i+self.numSamplesEP < self.tSpan / self.dt):
                            self.EPindex.append(i)
                        self.DBS[i+1]  = -self.DBSamp #second phase
                        i += 1 #skip to next iteration
                        tCounter = self.dt #reset time, account for time of second phase
                
    def advance(self):
        #linear parts
        #deterministic
        self.states[self.i+1,:] = self.states[self.i,:] + np.asarray(self.linearMatrix*np.matrix(self.states[self.i,:]).T).T * self.dt
        #stochastic
        self.states[self.i+1,4] += self.A * self.a * (self.noiseMean*self.dt + self.noiseSigma*np.random.normal(loc=0.0,scale=np.sqrt(self.dt)))
        
        #nonlinear parts, deterministic
        #could optimize
        self.states[self.i+1,3] += self.A * self.a * self.sigmoid(self.states[self.i,1]-self.states[self.i,2] + self.DBS[self.i+1]) * self.dt
        self.states[self.i+1,4] += self.A * self.a * self.C2 * self.sigmoid(self.C1 * self.states[self.i,0] + self.DBS[self.i+1]) * self.dt
        self.states[self.i+1,5] += self.B * self.b * self.C4 * self.sigmoid(self.C3 * self.states[self.i,0] + self.DBS[self.i+1]) * self.dt
        self.LFP[self.i+1] = self.states[self.i+1,1] - self.states[self.i+1,2]
        self.i += 1
        
    def solve(self):
        
        #init run to allow transients to settle
        self.generateDBS(1)
        for i in range(0,self.initN - 1):
            self.advance()
        self.LFP[self.i+1] = self.LFP[self.i]
        self.LFP = np.delete(self.LFP,range(0,self.i+1))
        self.states[self.i+1,:] = self.states[self.i,:]
        self.states = np.delete(self.states,range(0,self.i+1),0)
        self.i = 0
        
        #experimental run
        self.generateDBS(0)
        for i in range(0,self.N-1):
            self.advance()
        self.LFP = self.LFP - np.mean(self.LFP)
        self.tVec = np.linspace(0,self.tSpan,self.N)
            
    def plotLFP(self):
        dbsScale = self.DBSamp/np.max(np.abs(self.LFP))
        plt.figure()
        plt.plot(self.tVec,self.LFP,self.tVec,self.DBS/dbsScale)
        plt.show()

    def PSD(self):
        self.f, self.Pxx = signal.welch(self.LFP,1/self.dt)
        plt.figure()
        plt.plot(self.f,100*self.Pxx/sum(self.Pxx)) #not correct
        plt.show()
        
def main():
    nmm = NMM()
    nmm.solve()
    nmm.NNEI()
    nmm.plotLFP()
    nmm.PSD()
    return nmm