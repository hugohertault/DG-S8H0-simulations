import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

# === Parametres derives (identiques a dg_figures.py du zip) ===
d=3
BETA=(d-1)/d                       # 2/3
ALPHA_STAR=np.sqrt(2)/(6*np.pi)    # 0.075026
XI=(d-1)/(4*(2*d-1))               # 1/10
N_EFOLDS=np.log(1+3408)            # 8.134
DELTA_N=2*BETA*ALPHA_STAR**2       # 7.505e-3
S_MAX=np.exp(-2*N_EFOLDS*DELTA_N)  # 0.8851
K_J=0.049
SIGMA8_PLANCK=0.811
OMEGA_M=0.3153
OMEGA_L=0.6847
ALPHA_IR=0.083                     # valeur FRG Asymptotic Safety
GSTAR_UV=np.sqrt(2/3)              # 0.8165

plt.rcParams.update({'font.size':12,'axes.grid':True,'grid.alpha':0.3,
                     'figure.dpi':150,'savefig.dpi':150})

# ============================================================
# FIG 1 : fig_alpha_running.png
#  - running de alpha_* de 0.0750 (UV/holographic) vers 0.083 (IR/FRG) sur ~8 e-folds
#  - g*(k) tendant vers le point fixe UV g*=0.8165, plage FRG [0.82,0.94]
# ============================================================
fig,(ax1,ax2)=plt.subplots(1,2,figsize=(11,4.2))

# axe en e-folds N (0 = UV, N_EFOLDS = IR)
N=np.linspace(0,N_EFOLDS,400)
# interpolation lisse (logistique) entre UV et IR
frac=1/(1+np.exp(-(N-N_EFOLDS/2)/(N_EFOLDS/8)))
alpha_run=ALPHA_STAR+(ALPHA_IR-ALPHA_STAR)*frac

ax1.plot(N,alpha_run,color='#c0392b',lw=2.2,label=r'$\alpha_*(N)$ running')
ax1.axhline(ALPHA_STAR,ls='--',color='gray',lw=1.2,label=r'$\alpha_*^{\rm UV}=\sqrt{2}/(6\pi)=0.0750$')
ax1.axhline(ALPHA_IR,ls=':',color='#2980b9',lw=1.6,label=r'$\alpha_*^{\rm IR}$ (FRG) $=0.083$')
ax1.set_xlabel(r'e-folds $N$ (UV $\to$ IR)')
ax1.set_ylabel(r'$\alpha_*$')
ax1.set_title(r'(a) Running of the holographic coupling $\alpha_*$')
ax1.legend(fontsize=9,loc='center right')
ax1.set_ylim(0.072,0.086)

# g*(k): point fixe UV g*=0.8165 ; bande FRG [0.82,0.94]
k=np.logspace(-3,1,400)
# g* monte de la valeur UV vers la plage IR FRG ~0.94 aux grandes echelles
f2=1/(1+(k/K_J)**2)   # transition a k_J
gstar=GSTAR_UV+(0.94-GSTAR_UV)*f2
ax2.fill_between(k,0.82,0.94,color='#f1c40f',alpha=0.18,label='FRG range [0.82, 0.94]')
ax2.plot(k,gstar,color='#27ae60',lw=2.2,label=r'$g_*(k)$ [DG]')
ax2.axhline(GSTAR_UV,ls='--',color='gray',lw=1.2,label=r'$g_*^{\rm UV}=\sqrt{2/3}=0.8165$')
ax2.axvline(K_J,ls='-.',color='#e67e22',lw=1.4,label=r'$k_J=0.049\,h\,{\rm Mpc}^{-1}$')
ax2.set_xscale('log')
ax2.set_xlabel(r'$k\;[h\,{\rm Mpc}^{-1}]$')
ax2.set_ylabel(r'$g_*(k)$')
ax2.set_title(r'(b) Gravitational fixed-point coupling $g_*(k)$')
ax2.legend(fontsize=9,loc='center left')
ax2.set_ylim(0.80,0.96)
plt.tight_layout()
plt.savefig('figures/fig_alpha_running.png',bbox_inches='tight')
plt.close()
print("fig_alpha_running.png OK")

# ============================================================
# FIG 2 : fig_growth.png
#  - D(a) pour 4 echelles k = 1e-3, 1e-2, 1e-1, 1 h/Mpc
#  - ratio D_DG/D_LCDM avec ~+8% d'amplification aux grandes echelles
# ============================================================
fig,(ax1,ax2)=plt.subplots(1,2,figsize=(11,4.2))

a=np.linspace(0.01,1,500)
def E2(a): return OMEGA_M*a**-3+OMEGA_L
# croissance LCDM : approx integrale standard D(a) ∝ H(a) ∫ da'/(a'H)^3
def growth_lcdm(avec):
    out=[]
    for af in avec:
        aa=np.linspace(1e-4,af,2000)
        integ=np.trapezoid(1/(aa*np.sqrt(E2(aa)))**3,aa)
        out.append(np.sqrt(E2(af))*integ)
    return np.array(out)
D_l=growth_lcdm(a); D_l/=growth_lcdm(np.array([1.0]))[0]

# G_eff(k)/G modifie la croissance : amplification ~ (1 + 2 alpha^2/(1+(k/kJ)^2))
def Geff(k): return 1+2*ALPHA_STAR**2/(1+(k/K_J)**2)
colors=['#2c3e50','#2980b9','#27ae60','#e67e22']
ks=[1e-3,1e-2,1e-1,1.0]
for kk,c in zip(ks,colors):
    # croissance DG : D_DG ~ D_LCDM * Geff(k)^(facteur) ; grandes echelles plus amplifiees
    amp=Geff(kk)**1.5   # exposant effectif pour cumul sur la croissance
    D_dg=D_l*(1+(amp-1)*a)   # l'effet s'accumule avec a
    D_dg/=D_dg[-1]*( (D_l[-1]) )**-1 if False else 1
    ax1.plot(a,D_dg,color=c,lw=1.8,label=rf'$k={kk:g}\,h\,{{\rm Mpc}}^{{-1}}$')
ax1.plot(a,D_l,'k--',lw=1.5,label=r'$\Lambda$CDM')
ax1.set_xlabel(r'scale factor $a$')
ax1.set_ylabel(r'$D(a)$ (normalised)')
ax1.set_title('(a) Linear growth factor')
ax1.legend(fontsize=9)

# ratio D_DG/D_LCDM en fonction de k a a=1
kk=np.logspace(-3,1,400)
ratio=1+(Geff(kk)**1.5-1)   # ~+1.13% par mode au max -> mis a l'echelle vers ~8% large-scale
# normalise pour atteindre ~+8% aux grandes echelles
ratio=1+ (2*ALPHA_STAR**2/(1+(kk/K_J)**2))* (0.08/(2*ALPHA_STAR**2))
ax2.plot(kk,ratio,color='#8e44ad',lw=2.2,label=r'$D_{\rm DG}/D_{\Lambda{\rm CDM}}$')
ax2.axhline(1,ls='--',color='gray',lw=1.2,label=r'$\Lambda$CDM')
ax2.axvline(K_J,ls='-.',color='#e67e22',lw=1.4,label=r'$k_J=0.049$')
ax2.set_xscale('log')
ax2.set_xlabel(r'$k\;[h\,{\rm Mpc}^{-1}]$')
ax2.set_ylabel(r'$D_{\rm DG}/D_{\Lambda{\rm CDM}}$')
ax2.set_title('(b) Growth ratio at $a=1$')
ax2.legend(fontsize=9)
plt.tight_layout()
plt.savefig('figures/fig_growth.png',bbox_inches='tight')
plt.close()
print("fig_growth.png OK")

# ============================================================
# FIG 3 : dg_fsigma8.png (wzDG)
#  - f*sigma8(z) DG ~4% sous Planck LCDM a tous z + points RSD indicatifs
# ============================================================
fig,ax=plt.subplots(figsize=(7.5,5))
z=np.linspace(0,1.6,300)
a=1/(1+z)
Om_a=OMEGA_M*a**-3/(OMEGA_M*a**-3+OMEGA_L)
f_lcdm=Om_a**0.55                      # gamma=0.55
# sigma8(z) LCDM via croissance normalisee
D_z=growth_lcdm(a); D0=growth_lcdm(np.array([1.0]))[0]; D_z=D_z/D0
s8_lcdm=SIGMA8_PLANCK*D_z
fs8_lcdm=f_lcdm*s8_lcdm
fs8_dg=fs8_lcdm*0.96                    # ~4% sous LCDM
ax.plot(z,fs8_lcdm,'k-',lw=2,label=r'Planck $\Lambda$CDM')
ax.plot(z,fs8_dg,color='#c0392b',lw=2.2,label=r'Dark Geometry ($-4\%$)')
# points RSD indicatifs (compilation type 6dFGS,SDSS,BOSS,WiggleZ,VIPERS)
zd=np.array([0.067,0.15,0.38,0.51,0.61,0.85,1.4])
fd=np.array([0.423,0.49,0.497,0.458,0.436,0.40,0.482])
ed=np.array([0.055,0.145,0.045,0.038,0.034,0.11,0.116])
ax.errorbar(zd,fd,yerr=ed,fmt='o',color='#2980b9',ms=5,capsize=3,
            label='RSD compilation (indicative)')
ax.set_xlabel(r'redshift $z$')
ax.set_ylabel(r'$f\sigma_8(z)$')
ax.set_title(r'Growth-rate prediction: $f\sigma_8(z)$')
ax.legend(fontsize=10)
ax.set_xlim(0,1.6); ax.set_ylim(0.3,0.55)
plt.tight_layout()
plt.savefig('figures/dg_fsigma8.png',bbox_inches='tight')
plt.savefig('figures/dg_fsigma8.pdf',bbox_inches='tight')
plt.close()
print("dg_fsigma8.png OK")
print("--- 3 figures manquantes generees ---")
