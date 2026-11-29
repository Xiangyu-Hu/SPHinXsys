"""Velocity and piecewise-conductivity transient eigenfunction references."""
import csv
from pathlib import Path
import numpy as np
from scipy.optimize import brentq

OUT = Path(__file__).resolve().parent
TIMES = (4.1, 10.1, 20.1, 80.1)
LAYERS = {'two': ((-.5, 0., .015), (0., .5, .005)),
          'three': ((-.5, 0., .015), (0., .25, .01), (.25, .5, .005))}

def advance(omega, k, distance, state):
    angle=omega*distance/np.sqrt(k)
    c,s=np.cos(angle),np.sin(angle)
    z=np.sqrt(k)
    # State holds temperature and k*dT/dy divided by omega, with rho*cp=1.
    return c*state[0]+s*state[1]/z, -z*s*state[0]+c*state[1]

def right_end(omega, layers):
    state=(0.,1.)
    for lo,hi,k in layers:
        state=advance(omega,k,hi-lo,state)
    return state[0]

def eigenfunction(y, omega, layers):
    out=np.zeros_like(y)
    state=(0.,1.)
    for lo,hi,k in layers:
        sel=(lo<=y)&(y<=hi)
        out[sel]=advance(omega,k,y[sel]-lo,state)[0]
        state=advance(omega,k,hi-lo,state)
    return out

def steady(y,layers):
    q=1/sum((hi-lo)/k for lo,hi,k in layers)
    return 1-q*sum(np.clip(y-lo,0,hi-lo)/k for lo,hi,k in layers)

def temperatures(y,layers,count):
    grid=np.arange(.001,80.,.007)
    signs=np.array([right_end(w,layers) for w in grid])
    changes=np.flatnonzero(signs[:-1]*signs[1:]<0)
    assert len(changes)>=count
    qx,qw=np.polynomial.legendre.leggauss(160)
    yp=np.concatenate([lo+(qx+1)*(hi-lo)/2 for lo,hi,_ in layers])
    wp=np.concatenate([qw*(hi-lo)/2 for lo,hi,_ in layers])
    deficit=-steady(yp,layers)
    result=np.tile(steady(y,layers),(len(TIMES),1))
    for i in changes[:count]:
        w=brentq(right_end,*grid[i:i+2],args=(layers,),xtol=1e-13)
        psi=eigenfunction(yp,w,layers)
        amp=np.dot(wp,deficit*psi)/np.dot(wp,psi**2)
        result += (amp*np.exp(-w*w*np.asarray(TIMES)))[:,None] * eigenfunction(y,w,layers)
    return result

y=np.linspace(-.5,.5,201)
for label,layers in LAYERS.items():
    out=temperatures(y,layers,32)
    assert np.max(abs(out-temperatures(y,layers,16)))<1e-10
    assert np.allclose(out[:,0],1) and np.allclose(out[:,-1],0)
    assert np.all(np.diff(out,axis=1)<=1e-10)
    np.savetxt(OUT/f'exact_temperature_{label}.csv',np.c_[y,out.T,steady(y,layers)],
               delimiter=',',fmt='%.10g',header='y,T_t4p1,T_t10p1,T_t20p1,T_t80p1,T_steady',comments='')
    print(label,out[:,100],steady(np.array([0.,.25]),layers))

fluid=y[y<=0]
u=-fluid*(fluid+.5)/.02
assert np.isclose(u.max(),3.125)
np.savetxt(OUT/'exact_velocity.csv',np.c_[fluid,u],delimiter=',',fmt='%.10g',header='y,uz',comments='')
