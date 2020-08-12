#-------------------------------------------------------------------------------
#--Copyright (c) 2017  Aalto University
#--
#--Permission is hereby granted, free of charge, to any person obtaining a copy
#--of this software and associated documentation files (the "Software"), to deal
#--in the Software without restriction, including without limitation the rights
#--to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
#--copies of the Software, and to permit persons to whom the Software is
#--furnished to do so, subject to the following conditions:
#--
#--The above copyright notice and this permission notice shall be included in all
#--copies or substantial portions of the Software.
#--
#--THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
#--IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
#--FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
#--AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
#--LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
#--OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
#--SOFTWARE.
#-------------------------------------------------------------------------------

# Structure, functions and almost all comments are copied from Matlab code done by Enrico Roverato

import os
import cmd
import sys
if not (os.path.abspath('../../thesdk') in sys.path):
    sys.path.append(os.path.abspath('../../thesdk'))

#from thesdk import *
#from rtl import *
#from rtl.testbench import *
#from rtl.testbench import testbench as vtb
#from eldo import *
#from eldo.testbench import *
#from eldo.testbench import testbench as etb 
#from module1 import spectrum_analyzer
import pdb
import numpy as np
import scipy.signal as sig
import matplotlib.pyplot as plt
class NR(): #rtl,eldo,thesdk
    def __init__(self,BW,osr,Nsymb,qam_type,bits,*arg): 
            self.bits=bits
            if not hasattr(BW,"__len__") :
                self.BW=[BW]
            else:
                self.BW=BW
            self.osr=osr #integer oversampling ratio
            self.fil="on"
            self.equalizer="on"
            self.Nsymb=int(Nsymb) #number of OFDM symbols
            self.qam_type=qam_type #constellation type ('16QAM' or '64QAM')
            self.cnstl=self.genMultiQAM(self.BW,self.Nsymb,self.qam_type,self.bits)
            self.s_struct, self.f_off=self.genMultiLTEdownlink(self.BW,self.Nsymb,self.osr,self.cnstl)
            self.rec_s=None
            self.dem=self.demMultiLTEdownlink(self.s_struct["s"],self.BW,self.s_struct["Fs"],self.f_off)
            self.dem_bits, self.dem_cnstl_vec=self.MultiQAMtoBit(self.qam_type,self.dem)
            self.EVM,self.rxDataSymbols=self.measMultiEVMdownlink(self.s_struct["cnstl"],self.dem)

            a=6



    def MultiQAMtoBit(self,qam_type,dem):
        bits=[]
        dem_cnstl_vec=[]
        for i in range(0,len(dem)):
            temp1,temp2=self.QAMtoBit(qam_type,dem[i])
            bits.append(temp1)
            dem_cnstl_vec.append(temp2)

        return bits, dem_cnstl_vec

    def measMultiEVMdownlink(self,cnstl,dem):

        N_BW=len(cnstl)
        EVM=np.zeros(N_BW)
        rxDataSymbols=[]
        # measure EVM separately for each constellation
        for i in range(0,N_BW):
            if cnstl[i]!=[]:
                EVM1,rxDataSymbols1=self.measEVMdownlink(cnstl[i],dem[i])
                EVM[i]=EVM1
                rxDataSymbols.append(rxDataSymbols1)

            else:
                rxDataSymbols.append([])
        return EVM, rxDataSymbols




    def demMultiLTEdownlink(self,sign,BW,Fs,f_off):
        FFRwpos=0
        N_BW=BW.size
        cnstl=[]
        #t=np.arange(0,sign.size)/Fs # initialize time vector (for mixing)
        t=sign[:,0]
        s=sign[:,1]+1j*sign[:,2]
        # demodulate carriers
        for i in range(0,N_BW):
            BWi=BW[i]
            if BWi>0:
                # mix current carrier so that it is centered at 0 Hz
                v_mixed=s*np.exp(-1j*2*np.pi*f_off[i]*t)
                # calculate OSR of current carrier
                dl_osrl=self.LTEparameters(BWi)
                osr=np.around(Fs/dl_osrl["Fs"])

                v_filt=v_mixed

                a=self.demLTEdownlink(v_filt,BWi,osr)
                cnstl.append(a)
            else:
                cnstl.append([])
        return cnstl



    



    def genMultiLTEdownlink(self,BW,NOFDMsym,tot_osr,cnstl):
        #NOFDMsym=cnstl[0][0].size
        N_BW=BW.size

        # get integers proportional to base sampling rates
        # get also their LCM (least common multiple)
        BW_vect_abs=np.abs(BW)
        NFFT=np.zeros(BW.size)
        LCM=int(1)
        for i in range(0,N_BW):
            up=self.LTEparameters(0,BW_vect_abs[i])
            NFFT[i]=int(up["NFFT"])
            LCM=np.lcm(LCM,int(up["NFFT"]))
        # get integer proportional to overall sampling rate
        NFFT_tot_min=np.sum(NFFT)
        NFFT_tot=tot_osr*LCM*np.ceil(NFFT_tot_min/LCM)
        # calculate individual oversampling ratios
        osr=NFFT_tot*np.ones(NFFT.size)/NFFT


        up=self.LTEparameters(0,BW_vect_abs[0],osr[0])
        N_ofdm1=np.ceil(NOFDMsym/7)
        slength=int(up["Nofdm1"]*N_ofdm1+up["Nofdm2"]*(NOFDMsym-N_ofdm1))
        Fs=up["Fs"]
        smatrix=np.zeros((int(slength),int(N_BW)),complex)
        cnstlmatrix=[]
        # generate carriers
        for i in range(0,N_BW):
            BWi=BW[i]
            if BWi>0:

                out=self.genLTEdownlink(BWi,NOFDMsym,int(osr[i]),cnstl[i])
                cnstlmatrix.append(out["cnstl"])
                smatrix[:,i]=out["s"]
            else:
                cnstlmatrix.append([])
        s_raw=np.zeros(slength,complex)
        BWtot=np.sum(BW_vect_abs) # get total bandwidth (in Hz)

        # mix carriers to proper frequency offset
        f_off=np.zeros(N_BW)
        t_vect=np.arange(0,slength)/Fs

        for i in range(0,N_BW):
            BWi=BW[i]
            if BWi>0:
                f_off[i]=np.sum(BW_vect_abs[0:i])+BWi/2-BWtot/2
                s_raw=s_raw+smatrix[:,i]*np.exp(1j*2*np.pi*f_off[i]*t_vect)


        s=self.normalize(s_raw,"max",1) # normalize final signal to 1
        output_format=np.transpose(np.vstack((t_vect, np.real(s),np.imag(s))))
        out={
        "s":output_format,
        "cnstl":cnstlmatrix,
        "Fs":Fs,
        
        }

        return out,  f_off



    def genMultiQAM(self,BW,Nsymb,qam_type,bits):

        N_BW=BW.size
        cnstl=[]
        for i in range(0,N_BW):
            BWi=BW[i]
            if BWi>0:
                a=self.genQAM(BWi,Nsymb,qam_type,bits[i])
                cnstl.append(a)
            else:
                cnstl.append([])
        return cnstl
    
    def NRparameters(self,mu,BW,*arg):
       
        N_slot_in_subframe=2**mu
        SCS=2**mu*15e3
        Tc=1/(15e3*2**mu*NFFT)
        if mu <4:
            max_BW=49.5e6*2**mu
        else:
            max_BW=397.4e6
        
        RB=np.ceil(BW/(SCS*12))
        
        NFFT = 2^np.ceil(np.log2(RB*12/0.85))    # FFT size
        NFFT=max(128,NFFT)
        Tc=1/(15e3*2**mu*NFFT)
        Ts=1/(15e3*2048)
        k=Ts/Tc
        Fs = NFFT*15e3  # sampling frequency
        Ncp1 = 144*k*2**-mu+16*k      # length of cyclic prefix 0 and 7*2**mu
        Ncp2 = 144*k*2**-mu    # length of cyclic prefixes else
        Nofdm1 = 2208  # length of OFDM symbol 0
        Nofdm2 = 2192  # length of OFDM symbols 1-6
        Nslot = 15360  # slot length

        if len(arg)<1:
            osr=1
        else:
            osr=int(arg[0])

        # set parameters that are not proportional to BW:
        # - W     = EVM window length
        # - Lroll = optimum symbol rolloff length to keep EVM < 1%
        # - RB    = number of Resource Blocks
        W=0
        if NFFT==128:
            W=4
        elif NFFT==256:
            W=6
        elif NFFT==512:
            W=4
        elif NFFT==1024:
            W=6
        elif NFFT==2048:
            W=8
        if W==0:
            W=max(0,8-2*(11-(np.log2(NFFT))))
        up={
        "Fs":Fs*osr,
        "NFFT":NFFT*osr,
        "Ncp1":Ncp1*osr,
        "Ncp2":Ncp2*osr,
        "Nofdm1":Nofdm1*osr,
        "Nofdm2":Nofdm2*osr,
        "Nslot":Nslot*osr,
        "W":W*osr,
        "RB":RB,
        "Nsc":RB*12, # number of occupied subcarriers
        "Lroll":Lroll
        }
        # calculate extremities of EVM window
        excl=up["Ncp2"]-up["W"] # number of CP samples not included in W
        up["n_l"]=up["W"]+excl/2 # start for EVMl
        up["n_h"]=excl/2 # start for EVMh
        up["n_b"]=int(round(up["Ncp2"]/2)) # start for EVMb ("best EVM")
        return up
        
    def genPSS(self,N_ID_2):

        # generate m-sequence

        n=np.arange(0,127)
        m=np.mod(n+43*N_ID_2,127)

        #arr=[]
        #for i in range(0,len(m)):
        #    arr.append(self.x(i))
        #d_PSS=1-2*np.array(arr)
    
        d_PSS=np.array( [ 1, -1, -1,  1, -1, -1, -1, -1,  1,  1, -1, -1, -1,  1,  1, -1, \
            1, -1,  1, -1, -1,  1,  1, -1, -1,  1,  1,  1,  1,  1 ,-1, -1,  1,\
            -1, -1 , 1, -1,  1, -1, -1, -1,  1, -1,  1,  1 , 1, -1, -1,\
            1,  1, -1,  1,  1,  1, -1,  1,  1,  1,  1,  1,  1, -1,  1,  1, -1,  1,  1, -1, -1,  1, -1,  1, \
            1, -1, -1, -1, -1,  1, -1, -1, -1,  1,  1,  1,  1, -1, -1, -1, -1, -1, -1, -1,  1,  1,  1, -1, \
            -1, -1,  1, -1, -1,  1,  1,  1, -1,  1, -1,  1,  1, -1,  1, -1, -1, -1, -1, -1,  1, -1,  1, -1, 1, -1,  1,  1,  1,  1, -1])
        d=d_PSS[m]
        return d



    #def x(self,m):
    #    if (m == 6) or (m == 5) or (m == 4) or (m == 2) or (m == 1):
    #        return 1
    #    elif (m == 0) or (m == 3):
    #        return 0
    #    else:
    #        i=m-7
    #        return (self.x(i + 4) + self.x(i)) % 2  

    
    def genDMRS(self,N_ID_cell,Nsymb):
        N_RB_maxDL = 110
        r = np.zeros((2*N_RB_maxDL, int(Nsymb)),complex);
        for i in range(0,Nsymb):
            # get slot number & symbol number within the slot
            ns=np.floor(i/14)
            l=i%14

            c_init=np.mod((2**17*(14*ns+l+1)*(2*N_ID_cell+1)+2*N_ID_cell+1),2**31)
            c=self.rnd3GPPGenerator(c_init, 4*N_RB_maxDL)
            # create reference-signal sequence
            ones=np.ones(int(len(c)/2))
            r[:,i]=np.add((1/(np.sqrt(2)))*np.subtract(ones,2*c[::2]),1j*(1/(np.sqrt(2)))*np.subtract(ones,2*c[1::2]))
            
        return r
        



    def genQAM(self,BW,Nsymb,qam_type,bits):
        up=self.LTEparameters(0,BW)
        Nsc=up["Nsc"]
        qam=np.array([],complex)

        if qam_type=="16QAM":
            M=16
            if  len(bits)%np.log2(M)!=0:
                bits=np.pad(bits,(0,int(np.ceil(len(bits)/np.log2(M))*np.log2(M)-len(bits))),constant_values=0) 
            for i in range(0,int(len(bits)/np.log2(M))):
                d=1/np.sqrt(10)*((1-2*bits[4*i])*(2-(1-2*bits[4*i+2]))+1j*(1-2*bits[4*i+1])*(2-(1-2*bits[4*i+3])))
                qam=np.append(qam,d)
    

        elif qam_type=="4QAM":
            M=4
            if  len(bits)%np.log2(M)!=0:
                bits=np.pad(bits,(0,int(np.ceil(len(bits)/np.log2(M))*np.log2(M)-len(bits))),constant_values=0) 
            for i in range(0,int(len(bits)/np.log2(M))):
                d=1/np.sqrt(2)*((1-2*bits[2*i])+1j*(1-2*bits[2*i+1]))
                qam=np.append(qam,d)

        elif qam_type=="BPSK":
            M=2
            if  len(bits)%np.log2(M)!=0:
                bits=np.pad(bits,(0,int(np.ceil(len(bits)/np.log2(M))*np.log2(M)-len(bits))),constant_values=0) 
            for i in range(0,int(len(bits)/np.log2(M))):
                d=1/np.sqrt(2)*((1-2*bits[i])+1j*(1-2*bits[i]))
                qam=np.append(qam,d)

        elif qam_type=="256QAM":
            M=256
            if  len(bits)%np.log2(M)!=0:
                bits=np.pad(bits,(0,int(np.ceil(len(bits)/np.log2(M))*np.log2(M)-len(bits))),constant_values=0) 
            for i in range(0,int(len(bits)/np.log2(M))):
                d=1/np.sqrt(170)*((1-2*bits[8*i])*(8-(1-2*bits[8*i+2])*(4-(1-2*bits[8*i+4])*(2-(1-2*bits[8*i+6]))))+1j*(1-2*bits[8*i+1])*(8-(1-2*bits[8*i+3])*(4-(1-2*bits[8*i+5])*(2-(1-2*bits[8*i+7])))))
                qam=np.append(qam,d)
            
        else : # 64QAM
            M=64
            if  len(bits)%np.log2(M)!=0:
                bits=np.pad(bits,(0,int(np.ceil(len(bits)/np.log2(M))*np.log2(M)-len(bits))),constant_values=0) 
            for i in range(0,int(len(bits)/np.log2(M))):
                d=1/np.sqrt(42)*((1-2*bits[6*i])*(4-(1-2*bits[6*i+2])*(2-(1-2*bits[6*i+4])))+1j*(1-2*bits[6*i+1])*(4-(1-2*bits[6*i+3])*(2-(1-2*bits[6*i+5]))))  
                qam=np.append(qam,d)
        
        
        return qam


    def QAMtoBit(self,qam_type,cnstl):
        if cnstl ==[]:
            return [], []
        Nsc,N_symb=cnstl.shape # get some info from constellation matrix dimensions
        # determine system bandwidth from number of subcarriers
        if Nsc==72:
             BW = 1.4e6;
        elif  Nsc==180:
            BW = 3e6
        elif  Nsc== 300:
            BW = 5e6
        elif  Nsc== 600:
            BW = 10e6
        elif  Nsc== 900:
            BW = 15e6
        elif  Nsc== 1200:
            BW = 20e6
        else:
            return [], []

        dl=self.LTEparameters(BW) # get LTE parameters
        N_ID_1 = 0 # physical-layer cell-identity group
        N_ID_2 = 0 # physical-layer identity within the group
        N_ID_cell = 3*N_ID_1 + N_ID_2 # cell identity
        # initialize data constellations (non-normalized)
        DataSymbols_nnorm = np.copy(cnstl)
        # set CRS symbols to zero
        v_shift=N_ID_cell%6
        m=np.arange(0,2*dl["RB"])
        for l in np.arange(0,N_symb):
            if l%7==0 or l%7==4:
                v=3*((l%7)!=0)
                k=6*m+(v+v_shift)%6
                DataSymbols_nnorm[k,l] = 0
        
        # set PSS symbols to zero
        l = min(N_symb, 7)  
        k= np.arange(0,72) - 31 + int(dl["Nsc"]/2) - 5
        DataSymbols_nnorm[k, int(l-1)] = 0

        # vectorize constellations
        DataSymbols_vect = np.reshape(DataSymbols_nnorm,(DataSymbols_nnorm.size),order="F" );

        
        # keep only non-zero symbols

        DataSymbols_nzero = DataSymbols_vect[np.argwhere(DataSymbols_vect)]
        bit_vect=[]
        if qam_type=="16QAM":
            M=16
            m=np.log2(M)
        elif qam_type=="4QAM":
            M=4
            m=np.log2(M)
        elif qam_type=="BPSK":
            M=2
            m=np.log2(M)
        elif qam_type=="256QAM":
            M=256
            m=np.log2(M)
        else : # 64QAM
            M=64
            m=np.log2(M)
        
        for j in range(0,len(DataSymbols_nzero)):
            for i in range(0,M):
                bits=np.array(list(np.binary_repr(i,int(m))),dtype=int)
                if qam_type=="16QAM":
                    d=1/np.sqrt(10)*((1-2*bits[0])*(2-(1-2*bits[2]))+1j*(1-2*bits[1])*(2-(1-2*bits[3])))
                elif qam_type=="4QAM":
                    d=1/np.sqrt(2)*((1-2*bits[0])+1j*(1-2*bits[1]))
    

                elif qam_type=="BPSK":
                    d=1/np.sqrt(2)*((1-2*bits[0])+1j*(1-2*bits[0]))

                elif qam_type=="256QAM":
                    d=1/np.sqrt(170)*((1-2*bits[0])*(8-(1-2*bits[2])*(4-(1-2*bits[4])*(2-(1-2*bits[6]))))+1j*(1-2*bits[1])*(8-(1-2*bits[3])*(4-(1-2*bits[5])*(2-(1-2*bits[7])))))
            
                else : # 64QAM
                    d=1/np.sqrt(42)*((1-2*bits[0])*(4-(1-2*bits[2])*(2-(1-2*bits[4])))+1j*(1-2*bits[1])*(4-(1-2*bits[3])*(2-(1-2*bits[5]))))
                if np.abs(np.real(d)-np.real(DataSymbols_nzero[j]))<0.05 and  np.abs(np.imag(d)-np.imag(DataSymbols_nzero[j]))<0.05:
                    bit_vect.extend(bits)
                    break
        return np.array(bit_vect), DataSymbols_nzero
        
    def genLTEdownlink(self,BW,Nsymb,osr,cnstl):
        dl=self.LTEparameters(0,BW,osr)
        N_RB_maxDL = 110  # largest downlink bandwidth (in Resource Blocks)
        N_ID_1 = 0  # physical-layer cell-identity group
        N_ID_2 = 0  # physical-layer identity within the group
        N_ID_cell = 3*N_ID_1 + N_ID_2 # cell identity
        N_slots=np.ceil(Nsymb/7) # get total number of slots to be generated (round up)

        Nsym_cp2 = Nsymb - N_slots
        Nsamples = dl["Nofdm1"]*N_slots + dl["Nofdm2"]*Nsym_cp2 # get total number of samples

        #RE=np.copy(cnstl)
        RE=np.full((dl["Nsc"],Nsymb),None)
        #RE=np.zeros((dl["Nsc"],Nsymb),complex)
        for i in range(0,int(np.ceil(Nsymb/140))):
            if (Nsymb-i*140)>140:
                NsymbInGrid=140
            else:
                NsymbInGrid=(Nsymb-i*140)
            r_CRS=self.genCRS(N_ID_cell,NsymbInGrid) # CELL-SPECIFIC REFERENCE SIGNAL
            d_PSS=self.genPSS(N_ID_2) # PRIMARY SYNCHRONIZATION SIGNAL
            # map CRS
            v_shift=N_ID_cell%6
            m=np.arange(0,2*dl["RB"])
            mp=m+N_RB_maxDL-dl["RB"]
        

            for l in range(0,NsymbInGrid):
                if l%7==0 or l%7==4:
                    v=3*(l%7!=0)
                    k=6*m+(v+v_shift)%6

                    RE[k,i*140+l]=r_CRS[mp,l]
               
            # map PSS
            l=min([NsymbInGrid,7])-1 # if signal shorter that 1 slot --> anticipate PSS!
            k=np.arange(1,73)- 31 + dl["Nsc"]/2 - 5-1
            first=int(k[0])
            last=int(k[-1])

            RE[first:last+1,i*140+l]=np.concatenate((np.zeros(5),d_PSS,np.zeros(5))) # set 5+5 edge subcarriers to 0
        

        unusedOFDM=np.transpose(np.where(RE==None))
        unusedOFDM=unusedOFDM[np.lexsort((unusedOFDM[:,0], unusedOFDM[:,1]))]

        if len(cnstl)>len(unusedOFDM):
            raise Exception("Not enoigh OFSM sybols")
            #print("Not enough OFDM symbols")
            return None

        for i in range(0,len(cnstl)):
            l=unusedOFDM[i][1]
            k=unusedOFDM[i][0]
            RE[k,l]=cnstl[i]
        
        RE[RE==None]=0+0*1j
        RE=RE.astype(complex)
        #cnstl=np.pad(cnstl,(0,unusedOFDM-len(cnstl)),constant_values=0)
        #i=0
        #sync=min([Nsymb,7])-1
        #for l in range(0,Nsymb):
        #   for k in range(0, dl["Nsc"]):
        #       if l ==sync:
        #           if k in range(first,last+1):
        #               pass
        #           else:
        #               RE[k,l]=cnstl[i]
        #               i=i+1
        #       elif  l%7==0 or l%7==4:
        #           v=3*(l%7!=0)
        #           k2=6*m+(v+v_shift)%6
        #           if k in k2:
        #               pass
        #           else:
        #               RE[k,l]=cnstl[i]
        #               i=i+1
        #       else:
        #           RE[k,l]=cnstl[i]
        #           i=i+1
                
        
        # map resource elements to modulated subcarriers
        subcarriers=np.zeros((int(dl["NFFT"]),Nsymb),complex)
        subcarriers[int(dl["NFFT"]-dl["Nsc"]/2):int(dl["NFFT"])]=RE[0:int(dl["Nsc"]/2)]
        subcarriers[1:int(dl["Nsc"]/2)+1]=RE[int(dl["Nsc"]/2):]
        

        OFDMsymbols=np.transpose(np.fft.ifft(np.transpose(subcarriers))) # convert the subcarrier spectrum to time domain
        ext_symbols=np.concatenate((OFDMsymbols,OFDMsymbols,OFDMsymbols)) # extend symbols prior to windowing
        # set up Tukey window
        Lr=dl["Lroll"]*osr # symbol rolloff length accounting for osr
        w_rise=0.5*(1+np.cos(np.pi*np.arange(Lr+1,2*Lr+1)/Lr)) # window start
        w_fade=0.5*(1+np.cos(np.pi*np.arange(0,Lr)/Lr)) # window end
        # create Tukey window for the first OFDM symbol of each slot
        w_ofdm1=np.zeros(int(3*dl["NFFT"]),complex)
        w_ofdm1[int(dl["NFFT"]-dl["Ncp1"]-Lr/2):int(dl["NFFT"]-dl["Ncp1"]+Lr/2)]=w_rise # window start
        w_ofdm1[int(2*dl["NFFT"]-Lr/2-1):int(2*dl["NFFT"]+Lr/2-1)]=w_fade # window end
        w_ofdm1[int(dl["NFFT"]-dl["Ncp1"]+Lr/2):int(2*dl["NFFT"]-Lr/2-1)] = 1 # window center
        # create Tukey window for OFDM symbols 2 to 7 of each slot
        w_ofdm2to7=np.zeros(int(3*dl["NFFT"]),complex)
        w_ofdm2to7[int(dl["NFFT"]-dl["Ncp2"]-Lr/2):int(dl["NFFT"]-dl["Ncp2"]+Lr/2)] = w_rise;  
        w_ofdm2to7[int(2*dl["NFFT"]-Lr/2-1):int(2*dl["NFFT"]+Lr/2-1)] = w_fade  
        w_ofdm2to7[int(dl["NFFT"]-dl["Ncp2"]+Lr/2):int(2*dl["NFFT"]-Lr/2-1)] = 1 

        win_symbols=np.zeros((int(3*dl["NFFT"]),Nsymb),complex)
        # apply windowing to OFDM symbols
        for i in range(1,Nsymb+1):
                if i%7==1: # use first Tukey window
                    win_symbols[:,i-1]=ext_symbols[:,i-1]*w_ofdm1
                else: # use second Tukey window
                    win_symbols[:,i-1]=ext_symbols[:,i-1]*w_ofdm2to7
        # align OFDM symbols on the rows of a matrix (REALLY cryptic code!)
        xdim=Nsymb+2
        ydim=dl["Nofdm1"]+Nsamples+3*dl["NFFT"]
        sum_matrix=np.zeros((int(xdim),int(ydim)),complex)
        sum_matrix[0,0:int(3*dl["NFFT"])]=win_symbols[:,-1] # place front-end OFDM symbol

        for i in range(0,Nsymb):
            slot=np.floor(i/7)*dl["Nslot"] # current slot (in samples)
            symb=i%7 # current OFDM symbol in the slot
            i1=int(dl["Nofdm1"]+slot+symb*dl["Nofdm2"]+1) # start index
            i2=int(dl["Nofdm1"]+slot+symb*dl["Nofdm2"]+3*dl["NFFT"]) # end index
            sum_matrix[i+1,i1-1:i2]=win_symbols[:,i] # place symbol

        sum_matrix[Nsymb+1,int(-3*dl["NFFT"]):] = win_symbols[:,0] # place back-end OFDM symbol

        sum_vector=sum_matrix.sum(axis=0) # sum each column of the matrix
        raw_vector=sum_vector[int(2*dl["NFFT"]):int(2*dl["NFFT"]+Nsamples)] # discard tails of SC-FDMA vector
        
        # apply BB filter (if activated)
        if self.fil=="off":
            final_vector=raw_vector
        else:
            final_vector=self.LTEfilter(raw_vector,BW,osr)
            #final_vector=self.RRCfilter(raw_vector,BW,osr)

        s=self.normalize(final_vector,"max",1) # normalize output signal to 1
        out={
        "s":s,
        "cnstl":RE,
        "Fs":dl["Fs"]
        }

        return out




        
    def normalize(self,x,opt,k):
        # INPUTS:
        # x = input vector or matrix
        # opt = can be either "max", "pow", or "totpow"
        # k = input is normalized to this factor
        #     - if option = "max", then max(|Re(yi)|, |Im(yi)|) = k
        #     - if option = "pow" or "totpow", then the statistical power of y (or
        #       each of its columns) is k^2
        if opt=="max":
            test_matrix=np.concatenate((np.absolute(np.real(x)),np.absolute(np.imag(x))))
            max_value=test_matrix.max()
            y=k*x/max_value

        elif opt=="pow":
            pow=(np.absolute(x)**2).sum()/len(x)
            y=k*x/np.sqrt(pow)

        elif opt=="totpow":
            """TBD if needed"""
        return y

    def LTEfilter(self,raw_vector,BW,osr):
        # get sampling frequency
        up=self.LTEparameters(BW,osr)
        Fs=up["Fs"]
        # select filter parameters
        order=70*osr # filter order
        dF=600e3*BW/20e6  # half width of transition bandwidth
        Fc=BW/2 # center of transition bandwidth

        # filter LTE signal with circular convolution
        b=sig.remez(int(order+1),[0,Fc-dF,Fc+dF,0.5*Fs],[1,0],Hz=int(Fs)) 
        bb=b
        #while len(bb)<len(raw_vector):
        #   bb=np.concatenate((bb,b))
        bb=np.pad(b,(0,len(raw_vector)-len(b)),constant_values=0)
        s_fil=np.fft.ifft(np.fft.fft(raw_vector,len(raw_vector))*np.fft.fft(bb,len(raw_vector)))
        #s_fil=np.convolve(raw_vector,bb[0:len(raw_vector)],mode='same') 
        
        # compensate group delay (order/2)
        s_out=np.concatenate((s_fil[int(order/2):],s_fil[0:int(order/2)]))
        
        return s_out
        
    def RRCfilter(self,raw_vector, BW,osr):
        # get sampling frequency
        up=self.LTEparameters(BW,osr)
        Fs=up["Fs"]
        # select filter parameters
        order=70*osr # filter order
        N=order+1
        alpha=0.5

        """
        Generates a root raised cosine (RRC) filter (FIR) impulse response.
        Parameters
        ----------
        N : int
            Length of the filter in samples.
        alpha : float
            Roll off factor (Valid values are [0, 1]).
        Ts : float
            Symbol period in seconds.
        Fs : float
            Sampling Rate in Hz.
        Returns
        ---------
        time_idx : 1-D ndarray of floats
            Array containing the time indices, in seconds, for
            the impulse response.
        h_rrc : 1-D ndarray of floats
            Impulse response of the root raised cosine filter.
        """


        T_delta = 1/float(Fs)
        time_idx = ((np.arange(N)-N/2))*T_delta
        sample_num = np.arange(N, dtype=int)
        h_rrc = np.zeros(int(N), dtype=float)
        Ts=1
        #Ts=(0.5/7*10e-3)
        for x in sample_num:
            #t=(x-N/2)
            t = (x-N/2)*T_delta
            if t == 0.0:
                h_rrc[x] = (1.0 - alpha + (4*alpha/np.pi))
            elif alpha != 0 and (t == Ts/(4*alpha) or  t == -Ts/(4*alpha)) :
                h_rrc[x] = ((alpha/np.sqrt(2))*(((1+2/np.pi)* \
                        (np.sin(np.pi/(4*alpha)))) + ((1-2/np.pi)*(np.cos(np.pi/(4*alpha))))))
            else:
                h_rrc[x] =((np.sin(np.pi*t*(1-alpha)) +  \
                        4*alpha*(t)*np.cos(np.pi*t*(1+alpha)))/ \
                        (np.pi*t*(1-(4*alpha*t)*(4*alpha*t))))
        h_rrc=h_rrc/np.sqrt(sum(h_rrc**2))
        h_rrc=np.fft.fft(h_rrc)
        #bb=np.pad(h_rrc,(0,len(raw_vector)-len(h_rrc)),constant_values=0)
        bb=h_rrc
        # Different implementation of same filter

        Tsample =1/Fs #(0.5/7*10e-3)/up["NFFT"] # sampling period, should at least twice the rate of the symbol

        
        Tsymbol = osr * Tsample # pulse duration should be at least 2 * Ts
        span = 70 # number of symbols to span, must be even
        n = int(span*osr) # length of the filter = samples per symbol * symbol span

        # t_step must be from -span/2 to +span/2 symbols.
        # each symbol has "sps" number of samples per second. 
        #t_step = Tsample * np.linspace(-n/2,n/2,n+1) # n+1 to include 0 time
            #t_step = np.linspace(-n/2,n/2,n+1)/osr
            #BW = (1 + alpha) / Tsymbol
            #a = np.zeros_like(t_step)

            #for item in list(enumerate(t_step)):
            #   i,t = item
            #   # t is n*Ts
            #   if np.abs(np.abs(4.0*alpha*t)-1) < np.sqrt(10e-16):
            #       a[i] = 1/(2*np.pi*osr)*(np.pi*(alpha+1)*np.sin(np.pi*(alpha+1)/(4*alpha))-4*alpha*np.sin(np.pi*(alpha-1)/(4*alpha))+np.pi*(alpha-1)*np.cos(np.pi*(alpha-1)/(4*alpha)))
            #   elif t == 0:
            #       a[i] = -1/(np.pi*osr)*(np.pi*(alpha-1)-4*alpha)

            #   else:
            #       a[i] =  -4*alpha/osr*(np.cos((1+alpha)*np.pi*t)+np.sin((1-alpha)*np.pi*t)/(4*alpha*t))/(np.pi*((4*alpha*t)**2-1))

            #a=a/np.sqrt(sum(a**2))
            #bb=a
        #for item in list(enumerate(t_step)):
        #   i,t = item
        #   # t is n*Ts
        #   if (1-(2.0*alpha*t/Tsymbol)**2) == 0:
        #       a[i] = np.pi/4 * np.sinc(t/Tsymbol)
        #   elif t == 0:
        #       a[i] = np.cos(alpha * np.pi * t / Tsymbol)/ (1-(2.0*alpha*t/Tsymbol)**2)
            

        #   else:
        #       numerator = np.sinc( np.pi * t/Tsymbol )*np.cos( np.pi*alpha*t/Tsymbol )
        #       denominator = (1.0 - (2.0*alpha*t/Tsymbol)**2)
        #       a[i] =  numerator / denominator
        
        #a=a/np.sqrt(sum(a**2))
        #bb=np.pad(a,(0,len(raw_vector)-len(a)),constant_values=0)



        s_fil=np.fft.ifft(np.fft.fft(raw_vector,len(raw_vector))*np.fft.fft(bb,len(raw_vector)))
        #s_fil=np.convolve(raw_vector,bb[0:len(raw_vector)],mode='same') 
        
        # compensate group delay (order/2)
        s_out=np.concatenate((s_fil[int(order/2):],s_fil[0:int(order/2)]))
        
        return s_out

    def rnd3GPPGenerator(self,c_init, Mpn):
        Nc=1600
        x1=np.zeros(Mpn+Nc)
        x2=np.zeros(Mpn+Nc)
        x1[0]=1
        c_init_bit=np.binary_repr(int(c_init),31)
        for i in range(0,31):
            x2[i]=float(c_init_bit[30-i])
        # calculate m-sequences x1 and x2
        for i in range(0,Mpn+Nc-31):
            x1[i+31]=(x1[i+3]+x1[i])%2
            x2[i+31]=(x2[i+3]+x2[i+2]+x2[i+1]+x2[i])%2
        c=np.zeros(Mpn)
        # calculate pseudo-random sequence
        for n in range(0,Mpn):
            c[n]=(x1[n+Nc]+x2[n+Nc])%2
        return c
    
    def demLTEdownlink(self,sign,BW,osr):
        
        FFTwpos=0
        equalize=self.equalizer
        if self.fil=="on":
            #sign=self.RRCfilter(sign,BW,osr)
            sign=self.LTEfilter(sign,BW,osr)
        # get various parameters related to input signal
        dl=self.LTEparameters(BW,osr) # general LTE parameters
        N_sampl=len(sign) # total number of signal samples
        N_slots=np.floor(N_sampl/dl["Nslot"]) # number of slots (integer)
        rem_sampl=N_sampl-N_slots*dl["Nslot"] # remaining samples at signal tail
        N_symb=np.floor(rem_sampl/dl["Nofdm1"]) # number of OFDM symbols at signal tail
        if N_symb >0: # if at least one OFDM symbol, check for the next ones
            N_symb=1+np.floor((rem_sampl-dl["Nofdm1"])/dl["Nofdm2"])
        N_symb_TOT=7*N_slots+N_symb # total number of OFDM symbols (whole signal)

        N_RB_maxDL=110 # largest downlink bandwidth (in Resource Blocks)
        N_ID_1=0    # physical-layer cell-identity group
        N_ID_2=0    # physical-layer identity within the group
        N_ID_cell=3*N_ID_1+N_ID_2 # cell identity
        # generate PSS in the time-domain
        d_PSS=self.genPSS(N_ID_2) # generate PSS sequence
        # map PSS sequence to subcarriers
        PSSf=np.zeros((int(dl["NFFT"])),complex)
        PSSf[-31:]=d_PSS[0:31]
        PSSf[1:32]=d_PSS[31:62]
        PSSt=np.fft.ifft(PSSf) # convert to time-domain
        # find match of PSS within the input vector, by computing cross-correlation
        # and looking for its maximum
        pad=np.pad(PSSt, (0,len(sign)-len(PSSt)), constant_values=0)
        xcmax=np.argmax(np.absolute(np.correlate(sign,pad,"full"))) 
        # calculate ideal result of the cross-correlation maximum (see above)
        if N_symb_TOT==0:
            print("ERROR")
            return 0
        elif N_symb_TOT==1:
            xcmax_id = N_sampl + dl["Ncp1"]
        elif N_slots == 0:
            xcmax_id = N_sampl + dl["Nofdm1"] + (N_symb-2)*dl["Nofdm2"] + dl["Ncp2"]
        else:
            xcmax_id = N_sampl + dl["Nofdm1"] + 5*dl["Nofdm2"] + dl["Ncp2"]

        # circularly shift input vector so that PSS location becomes "as expected"
        invect_aligned = np.roll(sign,int(xcmax_id-xcmax)-1)
        # calculate shift of FFT window from "nominal" position (i.e. when CP is
        # completely discarded)
        FFTw_shift_1 = -dl["Ncp1"]/2 + FFTwpos
        FFTw_shift_2 = -1*np.ceil(dl["Ncp2"]/2) + FFTwpos
        OFDMmatrix = np.zeros((int(dl["NFFT"]), int(N_symb_TOT)),complex)
        # iterate through the OFDM symbols
        for index in range(0,int(N_symb_TOT)):
            # calculate slot and symbol indexes of current OFDM symbol
            slot=np.floor(index/7)
            symbol=index % 7
            # calculate start & end indexes of FFT window
            if symbol==0:
                i1 = slot*dl["Nslot"] + dl["Ncp1"] + FFTw_shift_1 + 1
                i2 = slot*dl["Nslot"] + dl["Ncp1"] + FFTw_shift_1 + dl["NFFT"]
            else:
                i1 = slot*dl["Nslot"] + dl["Nofdm1"] + (symbol-1)*dl["Nofdm2"] + dl["Ncp2"] + FFTw_shift_2 + 1
                i2 = slot*dl["Nslot"] + dl["Nofdm1"] + (symbol-1)*dl["Nofdm2"] + dl["Ncp2"] + FFTw_shift_2 + dl["NFFT"]
            # copy FFT window to symbol matrix
            OFDMmatrix[:, index] = invect_aligned[int(i1-1):int(i2)]

        # calculate compensation factor, due to shift of FFT window from "nominal"
        # position (i.e. when CP is completely discarded)
        k=np.arange(0,dl["NFFT"])
        e = np.outer(np.exp(-1j*2*np.pi*k*FFTw_shift_2/dl["NFFT"]) ,np.ones((int(N_symb_TOT))))
        for index in np.arange(0,int(N_symb_TOT),7):
            e[:, index] = np.exp(-1j*2*np.pi*k*FFTw_shift_1/dl["NFFT"])
        
        # calculate FFT and apply compensation factor
        subcarriers = np.multiply(np.transpose(np.fft.fft(np.transpose(OFDMmatrix))) , e)
        # map subcarriers to resource elements
        RE = np.zeros((int(dl["Nsc"]), int(N_symb_TOT)),complex)
        RE[0:int(dl["Nsc"]/2),:] = subcarriers[int(-dl["Nsc"]/2):,:]
        RE[int(dl["Nsc"]/2):,:] = subcarriers[1:int(dl["Nsc"]/2)+1,:]
        # if equalization is deactivated, return at this point already
        if equalize=='off':
            cnstl = RE;
            return cnstl
        # re-create CRS/PSS grid (i.e. post-FFT ideal reference signal)
        
        r_CRS = self.genCRS( N_ID_cell,int(N_symb_TOT));
        RE_id = np.ones((RE.shape),complex);
        v_shift = N_ID_cell% 6
        m = np.arange(0,int(2*dl["RB"]))
        mp = m + N_RB_maxDL - dl["RB"]

        for l in range(0,int(N_symb_TOT)):
            if l% 7 == 0 or l% 7 == 4:
                v = 3 * ((l% 7) !=0)
                k = 6*m + (v+v_shift)% 6
                RE_id[k,l] = r_CRS[mp,l]


        l = min(N_symb_TOT, 7) # if signal shorter that 1 slot --> anticipate PSS!
        k_PSS = np.arange(0,72) - 31 + int(dl["Nsc"]/2) - 5
        RE_id[k_PSS,int(l-1)] = np.concatenate((np.zeros(5),d_PSS,np.zeros(5))) # set 5+5 edge subcarriers to 0

        # calculate the complex ratios of the post-FFT acquired signal "RE" and the
        # post-FFT ideal signal "RE_id", for each reference symbol
        complex_ratios = np.divide(RE, RE_id)
        #test=np.argwhere(RE_id==0)
        a = np.absolute(complex_ratios)
        phi = np.angle(complex_ratios)
        #  unwrap phase of complex ratios at symbol #0 of each slot
        l = np.arange(0,N_symb_TOT,7,dtype=int)
        for k in (6*m + v_shift):
            for i in  np.arange(1,l.size):
                delta_phi = phi[k,int(l[i])] - phi[k,int(l[i-1])]
                if np.absolute(delta_phi) >= np.pi:
                    phi[k,l[i:]] = phi[k,l[i:]] - 2*np.pi*np.sign(delta_phi)
        # unwrap phase of complex ratios at symbol #4 of each slot
        l = np.arange(4,N_symb_TOT,7,dtype=int)
        for k in (6*m + (3+v_shift)%6):
            for i in np.arange(1,l.size):
                delta_phi = phi[k,l[i]] - phi[k,l[i-1]]
                if np.absolute(delta_phi) >= np.pi:
                    phi[k,l[i:]] = phi[k,l[i:]] - 2*np.pi*np.sign(delta_phi)

        # perform time averaging at each reference signal subcarrier of the complex
        # ratios (in TS 36.104 the time-averaging length is 10 subframes, here for
        # simplicity the time-averaging length is that of the signal)
        a_avg = np.zeros((int(dl["Nsc"])))
        phi_avg = np.zeros((int(dl["Nsc"])))
        l = np.arange(0,N_symb_TOT,7,dtype=int)

        for k in (6*m + v_shift):
            test=a[int(k),l]
            a_avg[int(k)] = np.mean(a[int(k),l])
            phi_avg[int(k)] = np.mean(phi[int(k),l])
        l = np.arange(4,N_symb_TOT,7,dtype=int)
        for k in (6*m + (3+v_shift)%6):
            a_avg[int(k)] = np.mean(a[int(k),l])
            phi_avg[int(k)] = np.mean(phi[int(k),l])

        # the equalizer coefficients for amplitude and phase "a_coeff" and
        # "phi_coeff" at the reference signal subcarriers are obtained by computing
        # the moving average in the frequency domain of the time-averaged reference
        # signal subcarriers, i.e. every third subcarrier (or sixth, if less than 5
        # OFDM symbols)
        a_coeff =np.zeros((int(dl["Nsc"])))
        phi_coeff = np.zeros((int(dl["Nsc"])))
        if N_symb_TOT < 5 : # no CRS transmitted on subcarriers 3, 9, 15, ...
            k = 6*m + v_shift
        else:
            m = np.arange(0,4*dl["RB"])
            k = 3*m + v_shift
        
        if N_symb_TOT == 1 or N_symb_TOT == 5: # exclude 5+5 null reference subcarriers around the PSS
            for i in np.concatenate((range(0,5),range(67,72))):
                if np.any(k+1 == k_PSS[i]):
                    ind_k_to_remove = np.argwhere(k+1 == k_PSS[i])
                    k = k[np.concatenate((np.arange(0,ind_k_to_remove-1),np.arange(ind_k_to_remove,-1)))]

        for i in np.arange(1,k.size+1):
            m_avg_w_length = min(2*i-1, 2*(k.size-i)+1, 19)
            m_avg_imp_resp = (np.ones((1, m_avg_w_length))) / m_avg_w_length
            test=np.dot(m_avg_imp_resp , a_avg[k[int(i-np.floor(m_avg_w_length/2)-1):int(i+np.floor(m_avg_w_length/2))]])
            a_coeff[k[int(i-1)]] = np.dot(m_avg_imp_resp , a_avg[k[int(i-np.floor(m_avg_w_length/2)-1):int(i+np.floor(m_avg_w_length/2))]])
            phi_coeff[k[int(i-1)]] = np.dot(m_avg_imp_resp , phi_avg[k[int(i-np.floor(m_avg_w_length/2)-1):int(i+np.floor(m_avg_w_length/2))]])
        
        #test= a_coeff[k]
        #test1=(k+1)
        # perform linear interpolation to compute coefficients for each subcarrier
        a_coeff = np.interp(np.arange(1,dl["Nsc"]+1), k+1, a_coeff[k] )
        phi_coeff = np.interp(np.arange(1,dl["Nsc"]+1), k+1, phi_coeff[k] )

        cnstl = np.zeros((RE.shape),complex)
        # equalize resource elements and return
        for i in np.arange(0,dl["Nsc"]):
            cnstl[i,:]=RE[i,:]/(a_coeff[i]*np.exp(1j*phi_coeff[i]))

        return cnstl




    def measEVMdownlink(self,cnstl, dem,*arg):

        

        Nsc,N_symb=cnstl.shape # get some info from constellation matrix dimensions
        # determine system bandwidth from number of subcarriers
        if Nsc==72:
             BW = 1.4e6;
        elif  Nsc==180:
            BW = 3e6
        elif  Nsc== 300:
            BW = 5e6
        elif  Nsc== 600:
            BW = 10e6
        elif  Nsc== 900:
            BW = 15e6
        elif  Nsc== 1200:
            BW = 20e6
        else:
            return 0,0
        if dem==[]:
            return 0,0
        Nsc_rx, N_symb_rx = dem.shape
        if Nsc!=Nsc_rx or   N_symb!=N_symb_rx:
            return 0,0
        dl=self.LTEparameters(BW) # get LTE parameters
        N_ID_1 = 0 # physical-layer cell-identity group
        N_ID_2 = 0 # physical-layer identity within the group
        N_ID_cell = 3*N_ID_1 + N_ID_2 # cell identity
        # initialize data constellations (non-normalized)
        rxDataSymbols_nnorm = np.copy(dem)
        refDataSymbols_nnorm = np.copy(cnstl)
        # set CRS symbols to zero
        v_shift=N_ID_cell%6
        m=np.arange(0,2*dl["RB"])
        for l in np.arange(0,N_symb):
            if l%7==0 or l%7==4:
                v=3*((l%7)!=0)
                k=6*m+(v+v_shift)%6
                rxDataSymbols_nnorm[k,l] = 0
                refDataSymbols_nnorm[k,l] = 0
        
        # set PSS symbols to zero
        l = min(N_symb, 7)  
        k= np.arange(0,72) - 31 + int(dl["Nsc"]/2) - 5
        rxDataSymbols_nnorm[k, int(l-1)] = 0
        refDataSymbols_nnorm[k, int(l-1)] = 0
        # set non-equalized symbols to zero
        if N_symb < 5:
            rxDataSymbols_nnorm[-5:,:] = 0
            refDataSymbols_nnorm[-5:,:] = 0
            
        else:
            rxDataSymbols_nnorm[-2:,:] = 0
            refDataSymbols_nnorm[-2:,:] = 0

        # vectorize constellations
        rxDataSymbols_vect = np.reshape(rxDataSymbols_nnorm,(rxDataSymbols_nnorm.size),order="F" );
        refDataSymbols_vect = np.reshape(refDataSymbols_nnorm,(refDataSymbols_nnorm.size),order="F" );

        #test=np.argwhere(refDataSymbols_vect)
        # keep only non-zero symbols
        #for i in range(0,len(rxDataSymbols_vect)):
        #   if np.abs(rxDataSymbols_vect[i])<10e-12:
        #       rxDataSymbols_vect[i]=0
        rxDataSymbols_nzero = rxDataSymbols_vect[np.argwhere(rxDataSymbols_vect)]
        refDataSymbols_nzero = refDataSymbols_vect[np.argwhere(refDataSymbols_vect)]
        # normalize constellation powers
        #rxDataSymbols = self.normalize(rxDataSymbols_nzero, 'pow', 1);
        #refDataSymbols = self.normalize(refDataSymbols_nzero, 'pow', 1);
        rxDataSymbols = rxDataSymbols_nzero
        refDataSymbols = refDataSymbols_nzero

        # calculate EVM using Matlab's built-in functions
        #Copied from https://github.com/TheSDK-blocks/f2_testbench/blob/master/f2_testbench/analyzers_mixin.py
        
        reference=refDataSymbols
        received=rxDataSymbols
        
        # Takes zeros into account
        pad=np.zeros(np.shape(received),complex)
        pad[:np.shape(reference)[0],:np.shape(reference)[1]]=reference
        reference=pad
        #for i in range(0,len(received)-len(reference)):
        #    reference=np.concatenate((reference, np.array([[0]],complex)))
        
        # Do not take zeros into account
        #received=np.delete(received,range(len(reference),len(received)))


        #Shape the vectors: time is row observation is column
        #if received.shape[0]<received.shape[1]:
        #    received=np.transpose(received)
        reference.shape=(-1,1)
        received.shape=(-1,1)

        #RMS for Scaling
        rmsref=np.std(reference)
        rmsreceived=np.std(received)
        #EVM=(np.mean(np.mean(np.abs(received-reference)**2,axis=0)/np.mean(np.abs(reference)**2,axis=0)))**(1/2)
        EVM=(np.mean(np.mean(np.abs(received-reference)**2,axis=0)/np.mean(np.abs(reference)**2,axis=0)))**(1/2)
        #EVM=10*np.log10(np.mean(np.mean(np.abs(received/rmsreceived*rmsref-reference)**2,axis=0)/np.mean(np.abs(reference)**2,axis=0)))
# Copied part ends
        
        return EVM, rxDataSymbols
        


        





    def define_io_conditions(self):
        
        # Input A is read to verilog simulation after 'initdone' is set to 1 by controller
        self.iofile_bundle.Members['A']._io_condition='initdone'
        # Output is read to verilog simulation when all of the outputs are valid, 
        # and after 'initdone' is set to 1 by controller
        self.iofile_bundle.Members['Z'].verilog_io_condition_append(cond='&& initdone')

def plot_PSD(x,a,*arg):
    if len(arg)>=1:
        Fs=int(arg[0])
        s=x.s_struct["s"]
        s=s[:,1]+1j*s[:,2]
        BW=x.BW[0]
    else:
        Fs = int(x.s_struct["Fs"])
        s=x.s_struct["s"]
        s=s[:,1]+1j*s[:,2]
        BW=x.BW
    

    #s=x.RRCfilter(s,BW,x.osr)
    #s=x.LTEfilter(s,BW,x.osr)
    Lsegm_perc = 10
    Fs_given = 0
    plot_color = 'k'
    win_type = 'tukey'
    param = 0.1
    overlap_perc = 50

    Fs_given = 1
    
    fmin = -Fs/2
    fmax = Fs/2

    Lsegm_perc = a
    a=len(s)
    Lsegm = round(len(s)*Lsegm_perc/100)
    noverlap = round(Lsegm * overlap_perc/100)
    win=sig.tukey(Lsegm,param)
    f,Pxx=sig.welch(s,Fs,win,Lsegm,noverlap=noverlap,detrend=False)
    
    y=10*np.log10(Pxx/max(Pxx))


    
    L = len(f)
    n1 = round((L-1)/Fs*fmin + (L+1)/2)
    n2 = round((L-1)/Fs * fmax + (L+1)/2)
    f_plot = f[n1-1:n2]
    y_plot = y[n1-1:n2]
    plt.figure()
    plt.plot(f_plot/(10**6),y_plot)
    plt.grid()
    plt.show()

def meas(x,Fs):
    s=x.s_struct["s"]
    s=s[:,1]+1j*s[:,2]
    f,Pxx=sig.periodogram(s,Fs,return_onesided=False)

    y=Pxx
    fmin = -Fs/2
    fmax = Fs/2
    L = len(f)
    n1 = int(round((L-1)/Fs*fmin + (L+1)/2))
    n2 = int(round((L-1)/Fs * fmax + (L+1)/2))
    f_plot = f[n1-1:n2]
    y_plot = y[n1-1:n2]
    plt.figure()
    #plt.pcolormesh(t, f, Sxx)
    plt.plot(f_plot/(10**6),y_plot)
    plt.grid()
    plt.show()


if __name__=="__main__":
    #import matplotlib.pyplot as plt
    #from  LTE_signal_studio import *
    #from  LTE_signal_studio.controller import controller as LTE_signal_studio_controller

    length=1024
    #method="multi"
    #method="single"
    rs=100e6
    #BW=np.ones(5)*1.4e6  # vector of carrier bandwidths (1.4, 3, 5, 10, 15, or 20 MHz)
    BW=np.array([20e6])
    #BW=10e6
    #QAM="16QAM"
    #QAM="64QAM"
    #QAM="256QAM"
    QAM="4QAM"
    #QAM="BPSK" # Not for downlink
    M=16
    nsc=72
    k=int(np.log2(M))
    bits=np.array([0,0,1,1])

    #bits=np.array(list(bits)*(int(240/4))) # same as ones in matlab nsymb 2 16qam
    #bits=np.array(list(bits)*(int(6000)))
    #bits=np.random.randint(2,size=1028*2) #Naymb=2
    bits=np.random.randint(2,size=7928*2)  #Nsymb=7
    #bits=np.random.randint(2,size=90000) 
    multi_bits=[bits]*len(BW)
    multi_bits[0]=[]
    osr=1
    Nsymb=10  #7 = Slot= 0.5 ms, 140 = frame = 10 ms.

    if not hasattr(BW,"__len__") :
        
        test=NR(BW,osr,Nsymb,QAM,bits)
        print(test.EVM)
        plt.figure()
        plt.plot(test.rxDataSymbols.real,test.rxDataSymbols.imag,'o')
        plt.show(block=False)
        a=plot_PSD(test,100)
        plt.show()
    elif  hasattr(BW,"__len__") :
        test=NR(BW,osr,Nsymb,QAM,multi_bits)
        a=np.transpose(np.vstack((test.s_struct["s"][:,0],test.s_struct["s"][:,1])))
        #np.savetxt('signal.csv',test.s_struct["s"],delimiter=',')

        plt.figure()
        plt.plot(test.s_struct["s"][:,0],test.s_struct["s"][:,1])
        plt.plot(test.s_struct["s"][:,0],test.s_struct["s"][:,2])
        plt.show(block=False)
        print(test.EVM)
        for i in range(0,BW.size):
            if test.EVM[i]!=0:
                plt.figure()
                plt.plot(test.rxDataSymbols[i].real,test.rxDataSymbols[i].imag,'o')
                plt.show(block=False)
    
   
    a=plot_PSD(test,100,test.s_struct["Fs"])
    print("tst")
	aaaass

   









