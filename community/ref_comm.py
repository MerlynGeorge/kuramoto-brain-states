"""
ref_comm.py is an independent numpy implementation of the community model in
kuramoto_comm.c (same random-number generator, same equations, same forward
Euler step), used only to check the C program.

USAGE
    python3 ref_comm.py KOUT_RATIO INIT_MODE OUT_FILE
    e.g.  python3 ref_comm.py 0.5 0 ref.dat
The other parameters are set in the line below (they must match the comm.in
used for the C run you compare with: N = 1600, 16 communities, 10 linked
oscillators, K_in/Kc = 1.5, 400 steps, report every 20 steps, seed 13597).
OUT_FILE has the same layout as the file written by  ./kuramoto_comm comm.dat
(time, r_c of each community, psi_c of each community), rounded to 5 decimals.
"""
import numpy as np, sys
N,SIG,KIN,KOUT,DT,STEPS,AVG,SEED,C,NL,INIT = 1600,1.0,1.5,0.5,0.05,400,20,13597,16,10,0
if len(sys.argv) > 1: KOUT = float(sys.argv[1])
if len(sys.argv) > 2: INIT = int(sys.argv[2])
Kc = SIG*np.sqrt(8/np.pi); KIn=KIN*Kc; KOu=KOUT*Kc; nc=N//C
M=2147483647; seed=SEED
def R():
    global seed
    seed = (seed*16807) % M
    return seed/2147483647.0
th=np.zeros(N); om=np.zeros(N)
for i in range(N):
    th[i]=2*np.pi*R()
    u1=R(); u2=R()
    om[i]=SIG*np.sqrt(-2*np.log(u1))*np.cos(2*np.pi*u2)
# NOTE: the C code draws theta, then omega via RandGauss (2 numbers): 3 per oscillator
if INIT==1:
    u=th[:nc]/(2*np.pi); t0=0.2*np.pi*(u-0.5); t0[t0<0]+=2*np.pi; th[:nc]=t0
out=[]
for step in range(1,STEPS+1):
    T=th.reshape(C,nc)
    cs=np.cos(T).sum(1)[:,None]; ss=np.sin(T).sum(1)[:,None]
    d=KIn*(ss*np.cos(T)-cs*np.sin(T))/nc
    L=np.roll(T,1,axis=0); Rr=np.roll(T,-1,axis=0)
    link=np.zeros((C,nc)); 
    link[:,:NL]=KOu*(np.sin(L[:,:NL]-T[:,:NL])+np.sin(Rr[:,:NL]-T[:,:NL]))
    th=th+DT*(om+(d+link).ravel())
    th-=2*np.pi*np.floor(th/(2*np.pi))
    if step%AVG==0:
        T=th.reshape(C,nc); z=np.exp(1j*T).sum(1)
        out.append(np.r_[step*DT,np.abs(z)/nc,np.angle(z)])
np.savetxt(sys.argv[3] if len(sys.argv)>3 else "ref.dat",np.array(out),fmt="%.5f")
