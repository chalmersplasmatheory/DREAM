"""Generate the thermal response functions. Only the universal speed integrals
are tabulated. Species populations, atomic rates and trapped geometry remain
runtime inputs. Temperatures in this file are theta = T/(m_e c^2).
"""
from pathlib import Path
import sys
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.linalg import qr, solve_triangular

N=6
THETA_MAX=.1

def quad(order):
    x,w=leggauss(order)
    return (x+1)*.5,w*.5

def polynomials(n):
    # A single well-conditioned basis for all temperatures.
    t,w=quad(100)
    x=8*t
    weight=w*x*x*np.exp(-x*x)*32/np.sqrt(np.pi)
    V=x[:,None]**np.arange(1,n+1)
    _,R=qr(np.sqrt(weight)[:,None]*V,mode='economic')
    return solve_triangular(R,np.eye(n))

def basis(x,theta,C):
    # The first column is a multiple of x, the exact momentum mode.
    # Divide the other columns by gamma^2 to include the Lorentz solution.
    k=np.arange(1,len(C)+1)
    V=x[...,None]**k
    B=V@C
    dB=((V*k)@C)/x[...,None]
    g2=1+2*theta*x[...,None]**2
    B[...,1:]/=g2
    dB[...,1:]=(dB[...,1:]-4*theta*x[...,None]*B[...,1:])/g2
    return B,dB

def speed(u,theta):
    # u^2=(gamma-1)/theta, x=p/sqrt(2 theta). The radial measure
    # w du = 4 x^2 exp(-u^2) dx / sqrt(pi) is normalized below.
    g=1+theta*u*u
    r=np.sqrt(1+.5*theta*u*u)
    return u*r,g,4/np.sqrt(np.pi)*u*u*np.exp(-u*u)*g*r

def conserving(theta,C,t,w,norm,order):
    """First-harmonic Beliaev--Budker bracket, integrated over 0<y<x.
    h_i=sqrt(3) B_i(x) n.e, with p parallel to n. Its scaled gradient
    is sqrt(3) H_i e, H_i=(B_i/x) I + (B_i' - B_i/x) nn. Average over e,
    and contract the gradient difference with the relativistic tensor.
    """
    u=8*t[:,None]
    v=u*t
    x,g,wx=speed(u,theta)
    y,h,wy=speed(v,theta)
    # Symmetry of the two triangles converts the prefactor 1/4 to 1/2.
    W=(.5*(8*w[:,None])*wx*(u*w)*wy/norm**2).ravel()
    bx,dx=basis(x,theta,C)
    by,dy=basis(y,theta,C)
    A=bx/x[...,None]
    B=by/y[...,None]
    a=(A-B).reshape(len(W),-1)
    b=np.broadcast_to(dx-A,dy.shape).reshape(len(W),-1)
    c=(B-dy).reshape(len(W),-1)
    # Angle between n and m. Cluster points near n=m and avoid cancellation
    # in d=(r-1)/(2 theta), r=gamma gamma' - 2 theta xy cos(angle).
    z,dz=quad(order)
    z=z**2
    dz=dz*4*z**1.5
    mu=1-2*z*z
    sin2=4*z*z*(1-z*z)
    xy=x*y
    d=((x-y)**2/(g*h+2*theta*xy+1))[...,None]+2*xy[...,None]*z*z
    r=1+2*theta*d
    q=d*(r+1)
    f=r*r/(g*h)[...,None]/(q*np.sqrt(q))
    # Angular averages of Tr(U), n.U.n, m.U.m, and mu*n.U.m.
    f0=f@(dz*sin2)
    tr=2*((f*q)@dz)+2*theta*xy**2*f0
    nn=(g*y)**2*f0
    mm=(h*x)**2*f0
    nm=g*h*xy*(f@(dz*sin2*mu))
    def form(p,v,q):
        return p.T@((W*v.ravel())[:,None]*q)
    mix=form(a,nn,b)+form(a,mm,c)+form(b,nm,c)
    block=form(a,tr,a)+form(b,nn,b)+form(c,mm,c)+mix+mix.T
    assert np.max(abs(block[:,0]))<1.e-10
    block[:,0]=block[0,:]=0.
    return (block+block.T)*.5

def generate(theta,n=N,order=72):
    C=polynomials(n)
    t,w=quad(order)
    u=8*t
    x,g,W=speed(u,theta)
    norm=8*(W@w)
    weight=8*w*W/norm
    B,dB=basis(x,theta,C)
    # DREAM FULL electron rates. Psi_j/sqrt(2 theta) is regular also at
    # theta=0 in the energy coordinate. K2scaled/sqrt(2 theta)=norm*sqrt(pi)/2.
    v=u[:,None]*t
    phi=np.exp(-v*v)/np.sqrt(1+.5*theta*v*v)
    p0=u*(phi@w)
    p1=u*((phi*(1+theta*v*v))@w)
    K2=norm*np.sqrt(np.pi)/2
    p2=2*theta*x*x
    tail=x*np.exp(-u*u)
    # Divide the deflection expression by theta before taking the cold limit.
    s=2*x*x*g*g
    D=((s+theta)*p0+(2*p2*p2-1)*p1+g*(1+theta*(2*p2-1))*tail)/(s*K2)
    S=(g*g*p1-theta*p0+(theta*g-1)*tail)/(g*g*K2)
    def gram(b,w):
        return b.T@((weight*w/x**3)[:,None]*b)
    de=np.log1p(u**5)/5
    di=np.log1p((2*x)**5)/5
    pitch=g*D
    radial=.5*g**3*S
    logP=gram(B,pitch*de)
    logD=gram(dB,radial*de)
    inc=logP+logD
    # The first coefficient represents momentum. Restore its null mode
    # in the extra energy-dependent log term only.
    inc-=np.outer(inc[:,0],inc[0,:])/inc[0,0]
    return dict(drive=B.T@(weight*x/g),norm=np.array([norm]),
                landau=conserving(theta,C,t,w,norm,order),lorentz=gram(B,g),
                deltaEE=inc,deltaEI=gram(B,g*di),
                testPitch=gram(B,pitch),testRadial=gram(dB,radial),
                logPitch=logP,logRadial=logD)
DEGREE=14

def table():
    # Chebyshev--Lobatto interpolation, including the cold end. Store only
    # lower triangles of the symmetric matrices, never fitted conductivities.
    z=np.polynomial.chebyshev.chebpts2(DEGREE+1)
    rows=[generate(.5*THETA_MAX*(s+1)) for s in z]
    result={}
    for name in rows[0]:
        vals=np.array([row[name] for row in rows])
        if vals.ndim==3:
            i,j=np.tril_indices(N)
            vals=vals[:,i,j]
        result[name]=np.polynomial.chebyshev.chebfit(z,vals,DEGREE).T
    return result

def write(path):
    with Path(path).open('w') as f:
        print('// Generated by tools/generate_thermal_basis.py. Do not edit.',file=f)
        print('#pragma once\nnamespace DREAM::ThermalBasis {',file=f)
        print(f'inline constexpr int N={N}, degree={DEGREE};',file=f)
        print(f'inline constexpr double maxTheta={THETA_MAX};',file=f)
        print('inline constexpr double coeff[N*N] = {',file=f)
        for row in polynomials(N):
            print('    '+', '.join(format(v,'.17g') for v in row)+',',file=f)
        print('};',file=f)
        for name,a in table().items():
            print(f'inline constexpr double {name}[][degree+1] = {{',file=f)
            for row in a:
                print('    {'+', '.join(format(v,'.17g') for v in row)+'},',file=f)
            print('};',file=f)
        print('}',file=f)

if __name__=='__main__':
    write(sys.argv[1])
