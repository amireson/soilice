import numpy as np
from numba import njit

try:
    from src_constitutiveFunctions import thetaFun, CFun, KFun, thermalKfun, SFCslope, GCEFun, CBFun
except ImportError:
    from .src_constitutiveFunctions import thetaFun, CFun, KFun, thermalKfun, SFCslope, GCEFun, CBFun

try:
    from src_plantFuns import rootUptake, soilEvaporation
except ImportError:
    from .src_plantFuns import rootUptake, soilEvaporation

#############################################
#
# CONSERVATION EQUATIONS (edit with 
# extreme caution)
#
#############################################

@njit(inline='always')
def Richards(t,psif,psie,T,TTop,z,dz,pars,evapPars,const,opts,nz,upperBC,E_PT,E_PS):

    # Get hydraulic conductivity
    K=(
        KFun(psif,psif,pars,const)*opts['cryoK']+
        KFun(psie,psif,pars,const)*(1-opts['cryoK'])
    )

    Kmid=(K[:-1]+K[1:])/2.0
    Ksurf=KFun(np.array([upperBC]),np.array([upperBC]),pars,const)

    # initialize vectors:
    q=np.zeros(nz+1)
    
    # Upper boundary: infiltration rate
    # Frozen conditions:
    qImax=-K[0]*(psie[0]/(dz[0]/2)-1)
    # Unfrozen conditions:
    if TTop>0.: qImax=-pars['Ks']*(psie[0]/(dz[0]/2)-1)
        
    q[0]=np.minimum(upperBC,qImax)*opts['infiltration']

    # Upper boundary: specified psie
    q[0]+= -(Ksurf[0]+K[0])/2*((psie[0]-upperBC)/(dz[0]/2)-1)*(1-opts['infiltration'])
    
    # lower boundary: free (gravity) drainage 
    q[-1]=K[-1]*opts['gravity']*opts['freeDrainage']
    
    # internal nodes
    cryoflow=-Kmid*((psif[1:]-psif[:-1])/((dz[1:]+dz[:-1])/2)-opts['gravity'])
    normflow=-Kmid*((psie[1:]-psie[:-1])/((dz[1:]+dz[:-1])/2)-opts['gravity'])
    q[1:-1]=opts['cryoGradient']*cryoflow+(1-opts['cryoGradient'])*normflow

    C=CFun(psie,pars)
    
    # Source term for root water uptake:
    sv=rootUptake(E_PT,psie,T,z,dz,evapPars)
    E_AT=np.sum(-sv*dz)
    # Source term for soil evaporation
    s_AS=soilEvaporation(E_PS,psie,T,dz,evapPars)
    sv[0]+=s_AS
    E_AS=-s_AS*dz[0]

    # continuity
    dthetaTdt=-(q[1:]-q[:-1])/dz+sv
    dpsiedt=1/C*dthetaTdt
    
    return dthetaTdt,dpsiedt,q,sv,E_AT,E_AS

@njit(inline='always')
def heatbalanceFun(t,psie,psif,T,TTop,TBot,jTopAdv,jTopBC,jBotBC,dz,pars,const,opts,nz,dthetaTdt,q,sv):

    # Determine the thermal cond and heat capacity for given temperature
    kappa=thermalKfun(psie,psif,T,pars,const)
    
    # Calculate the conductive heat flux:
    jd=np.zeros(nz+1)
    
    # Internal conduction fluxes using an average thermal conductivity:
    jd[1:-1]=-(kappa[1:]+kappa[:-1])/2*(T[1:]-T[:-1])/((dz[1:]+dz[:-1])/2)

    # Upper conduction boundary - no conduction (note jG comes in as advection, even if it is conduction):
    jd[0]=-kappa[0]*(T[0]-TTop)/(dz[0]/2.)*opts['conductionTop']
    jd[0] += jTopBC
    
    # Lower boundary - no conduction:
    jd[-1]=-kappa[-1]*(TBot-T[-1])/(dz[-1]/2.)*opts['conductionBot']
    jd[-1] += jBotBC
    
    # Calculate the advective heat flux:
    ja=np.zeros(nz+1)

    # Internal (central difference ~ consider changing this)
    # ja[1:-1]=q[1:-1]*const['rho_liq']*const['cp_liq']*(T[1:]+T[:-1])/2.

    # Internal (upstream T used for advection)
    ja[1:-1]=q[1:-1]*const['rho_liq']*const['cp_liq']*T[:-1]
    ja[1:-1][q[1:-1]<0]=q[1:-1][q[1:-1]<0]*const['rho_liq']*const['cp_liq']*T[1:][q[1:-1]<0]
    
    # Upper boundary:
    ja[0]=jTopAdv 

    # Lower boundary - free drainage:
    ja[-1]=q[-1]*const['rho_liq']*const['cp_liq']*T[-1]
    
    # Putting it all together
    j=jd+opts['withadv']*ja
    
    # Heat balance terms:
    Fdash=SFCslope(psie,psif,pars,const)
    CB=CBFun(psie,psif,pars,const)

    # Source terms:
    su=sv*const['cp_liq']*const['rho_liq']*T

    fluxDiv=-(j[1:]-j[:-1])/dz + su
    
    # Change in temperature in frozen conditions:
    storageTerm=(const['cp_ice']*T-const['lambda_f'])*const['rho_liq']*dthetaTdt
    denom=const['rho_liq']*Fdash*(T*(const['cp_liq']-const['cp_ice'])+const['lambda_f'])+CB
    dTdt=(fluxDiv-storageTerm)/denom

    # Change in temperature in unfrozen conditions:
    storageTermUF=const['cp_liq']*const['rho_liq']*T*dthetaTdt
    dTdtUF=(fluxDiv-storageTermUF)/CB

    # Combine correctly:
    dTdt[psie<=psif]=dTdtUF[psie<=psif]

    # Evapotranspiration energy flux associated with sensible heat of liquid water:
    jE=np.sum(-su*dz)
    
    return dTdt,j,jE

@njit(inline='always')
def ODEfunCall(t,DV,upperBC,TTop,TBot,TInf,jTopBC,jBotBC,E_PT,E_PS,z,dz,pars,evapPars,const,opts,nz):

    ind_psi=np.arange(nz)*2+2
    ind_T=np.arange(nz)*2+3
    psie=DV[ind_psi]
    T=DV[ind_T]
    
    psif=GCEFun(T,pars,const)
    psif=np.minimum(psie,psif)

    if opts['simulateFlow']:
        dthetaTdt,dpsiedt,q,sv,E_AT,E_AS=Richards(t,psif,psie,T,TTop,z,dz,pars,evapPars,const,opts,nz,upperBC,E_PT,E_PS)
    else:
        dthetaTdt=np.zeros(nz)
        dpsiedt=np.zeros(nz)
        q=np.full(nz+1, np.asarray(pars['q']).ravel()[0])
        sv=np.zeros(nz)
        E_AT=0.
        E_AS=0.

    if opts['simulateTransport']:
        TTopAdv=TInf
        if q[0]<0: TTopAdv=T[0]
        jTopAdv=q[0]*const['cp_liq']*const['rho_liq']*TTopAdv
        dTdt,j,jE=heatbalanceFun(t,psie,psif,T,TTop,TBot,jTopAdv,jTopBC,jBotBC,dz,pars,const,opts,nz,dthetaTdt,q,sv)
    else:
        dTdt=np.zeros(nz)
        j=np.zeros(nz+1)
        jE=0.
        
    dDVdt=np.zeros(2*nz+4)
    dDVdt[ind_psi]=dpsiedt
    dDVdt[ind_T]=dTdt
    dDVdt[0]=q[0]
    dDVdt[1]=j[0]
    dDVdt[-2]=q[-1]
    dDVdt[-1]=j[-1]

    return dDVdt

