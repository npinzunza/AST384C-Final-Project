import numpy as np
import scipy.integrate as integrate

# `rho_disk` and `rho_sphere` are inspired by Dehnen and Binney 1998
# the density is a function of ellipsoidal distance:
#   $m = \sqrt{R^2 - z^2/q^2}
def rho_disk(m,param_disk):
    sigma,Rm,Rd,zd = param_disk
    return sigma/(4*zd) * np.exp(-Rm/Rd - m/Rd)

def rho_sphere(m,param_sphere):
    rho0,r0,gamma,beta,rt,q = param_sphere
    return rho0 * (m/r0)**(-gamma)*(1 + m/r0)**(gamma-beta) * np.exp(-m**2/rt**2)

# formula from Galactic Dynamics by Binney and Tremaine
def v2c(R,q,rho,param,struct_u=True):
    return 4*np.pi*G(struct_u)*q * integrate.quad(lambda m: (rho(m,param)*m**2)/(np.sqrt(R**2 - m**2*(1-q**2))), 0,R)[0]

# in what are called "structure mass units", G=1 and velocities will be in kpc/Gyr
def G(struct_u=True):
    if struct_u: return 1.0
    else: return np.nan

class CONSTANTS():
    # numbers from Model 1 from Dehnen and Binney 1998

    # solar masses per structure unit
    SU = 222299.47

    # characteristic radii (kpc)
    R0 = 8.0
    Rds = .25*R0
    RISM = 2.0*Rds
    RM= 4.0

    # characteristic heights (kpc)
    zd_thin = 180.*10**(-3)
    zd_thick = 1.0
    zd_ISM = 40.*10**(-3)

    # each contribution of the disk components to the total surface density
    athin = .7
    athick = .05
    aISM = .25

    # scale surface densities (structure per kpc^3)
    Sdtot = 1905.0*10**6/SU
    S0 = 43.3*10**6/SU
    Sdthin = np.exp(R0/RD)*athin*S0
    Sdthick = np.exp(R0/RD)*athick*S0
    SdISM = np.exp((RM+R0)/RISM)*aISM*S0
    
    # scale densities (structure per kpc^3)
    rho0_bulge = .4271*10**9/SU
    rho0_halo = .7110*10**9/SU

    # characteristic radii (kpc)
    r0_bulge = 1.0
    rt_bulge = 1.9
    r0_halo = 3.83
    rt_halo = np.inf # this means we do not truncate the halo
    
    # negative power law profiles
    gamma_bulge=1.8
    beta_bulge=1.8
    gamma_halo=-2
    beta_halo=2.959

    # q values
    q_bulge=.6
    q_halo=.8
    
    # factor between total densities and local surface densities
    s = np.exp(R0/RD)*athin+np.exp(R0/RD)*athick+np.exp((RM+R0)/RISM)*aISM

    # kpc/Gyr to km/s conversion factor
    to_kms = 1/1.023


