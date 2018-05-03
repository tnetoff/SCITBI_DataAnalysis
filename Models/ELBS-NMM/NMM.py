import numpy as np
import matplotlib.pyplot as plt
import scipy.signal as signal
class NMM:
    def __init__(self,excitability):
        self.i = 0 #timestep index
        self.setModelParams(excitability) #model parameters from Wendling 2000, Bio Cybernetics
        self.setRunParams() #parameters for running simulation
        self.setDBSParams(5,6) #initial DBS params, call again to change for optimization
        
        self.LFP = np.zeros(self.initN + self.N) #preallocate generated potential data
        self.states = np.zeros((self.initN + self.N,6)) #states for 6d model
        
        #construct linear portion of model for matrix operations
        self.linearMatrix = np.matrix([0,0,0,1,0,0, 0,0,0,0,1,0, 0,0,0,0,0,1, -self.a**2,0,0,-2*self.a,0,0, 0,-self.a**2,0,0,-2*self.a,0, 0,0,-self.b**2,0,0,-2*self.b])
        self.linearMatrix = self.linearMatrix.reshape(6,6)
        
    def setModelParams(self,excitabilityRatio):
        #Synaptic Gains
        self.B = 22 #inh, mV
        Adefault = 3.25
        defaultRatio = Adefault/self.B
        spread = .078
        if(excitabilityRatio == 0):
            self.A = defaultRatio * (1-spread) * self.B
        elif(excitabilityRatio == 1):
            self.A = Adefault
        elif(excitabilityRatio == 2):
            self.A = defaultRatio * (1+spread) * self.B
        
        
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
        
        self.LFPgain = 20
        
    def setDBSParams(self,amp,freq):
        self.DBSamp = amp
        self.DBSfreq = freq #Hz
        #self.lengthEP = 0.125 #length of evoked potential to store (s)
        self.lengthEP = 1/self.DBSfreq
        self.numSamplesEP = int(np.ceil(self.lengthEP / self.dt))
        
    def setRunParams(self):
        self.dt = 1e-3 #timestep, s
        self.tSpan = 5 #total sim time, s
        self.initRun = 0.5 #time to allow transients to settle
        self.N = int(np.ceil(self.tSpan / self.dt)) #total number of timesteps
        self.initN = int(np.ceil(self.initRun / self.dt))
        
    def collectEPs(self):
        numEP2Ignore = 10
        ignore = self.EPindex[0:numEP2Ignore]
        for i in ignore:
            self.EPindex.remove(i)
        
        self.numEPs = len(self.EPindex)
        self.EPmat = np.zeros((self.numSamplesEP,self.numEPs))
        for i in range(0,self.numEPs):
            self.EPmat[:,i] = self.LFP[self.EPindex[i]:(self.EPindex[i]+self.numSamplesEP)]
        
    def NNEI(self):
        self.collectEPs()
        #self.FT = np.fft.rfft(self.EPmat,axis=0)
        #self.freqs = np.fft.rfftfreq(self.numSamplesEP,self.dt)
        k = self.DBSfreq * self.dt * self.numSamplesEP     
        self.kDFT = np.zeros(self.numEPs,dtype=complex)
        for i in range(0,self.numEPs):
            self.kDFT[i] = np.sum(self.EPmat[:,i] * np.exp(-1j * 2 * np.pi * k * np.arange(0,self.numSamplesEP) / self.numSamplesEP))
        self.NNEI = 1 - np.absolute(np.mean(self.kDFT / np.absolute(self.kDFT)))
        return self.NNEI
    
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
        self.LFP[self.i+1] = (self.states[self.i+1,1] - self.states[self.i+1,2])*self.LFPgain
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
    nmm = NMM(1)
    nmm.solve()
    nmm.NNEI()
    nmm.plotLFP()
    nmm.PSD()
    return nmm

def NNEItest(amp,freq):
    NNEIs = np.zeros(3)
    for i in range(0,3):
        nmm = NMM(i)
        nmm.setDBSParams(amp,freq)
        nmm.solve()
        NNEIs[i] = nmm.NNEI()

    print('NNEIs = ' + str(NNEIs))
    height = NNEIs[2] - NNEIs[0]
    midpoint = (NNEIs[0] + NNEIs[2])/2
    midpointDistance = 1-np.absolute(midpoint-NNEIs[1])/height
    
    heightCoeff = 3
    heightValue = height * heightCoeff
    
    midpointDistanceCoeff = 1
    midpointDistanceValue = midpointDistance * midpointDistanceCoeff
    

    print('height = ' + str(height) + ', value = ' + str(heightValue))
    print('midDistance = ' + str(midpointDistance) + ', value = ' + str(midpointDistanceValue))
    objective = -heightValue * midpointDistanceValue
    print('objective = ' + str(objective))
    plt.figure()
    plt.plot(NNEIs,'ro-',linewidth = 2.0)
    plt.axis([0, 2, 0, 1])
    
    
    
    
    
    
    
    
    
    
    