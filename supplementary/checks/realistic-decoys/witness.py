import sys; sys.path.insert(0,__file__.rpartition("/")[0] or ".")
import numpy as np, sympy as sp, exact_core as E, fast as Fm
free=[49.238826317067364, 88.86238162743398, 8.376776400682916]
x=E.state(free); print('exact saddle check:', E.core_spectrum_count(x))
for X in ['Mp_MKP3_dep','Mp']:
    f,wit=E.firing_decision(x,X); print(X,'fires',f,'witness w =',float(wit) if wit is not None else None)
    if f:
        w=float(wit); xf=Fm.ss(*free); J=Fm.jac(xf)
        ph=Fm.phi(J,X,w); print('  Phi(iw) =',ph, 'quadrant ok', ph.real<0 and ph.imag>0)
        a,b=Fm.binder(ph,w); xX=xf[Fm.IX[X]]
        print(f'  alpha={a:.4g} beta={b:.4g} x_X={xX:.4g} kon_max={b/xX*1e9:.3g}/M/s period={2*np.pi/w/60:.1f} min')
        # width of the firing window in w
        ws=np.logspace(np.log10(w)-2, np.log10(w)+2, 4001)
        ok=[]
        for ww in ws:
            p=Fm.phi(J,X,ww)
            ok.append(p.real<0 and p.imag>0)
        ok=np.array(ok); 
        if ok.any():
            i0,i1=np.where(ok)[0][[0,-1]]; print(f'  firing window w in [{ws[i0]:.4g},{ws[i1]:.4g}] (log-width {np.log10(ws[i1]/ws[i0]):.3f} decades), {ok.sum()}/{len(ok)} grid pts')
        kon=min(1e-2,(b-1e-5)/xX); koff=b-kon*xX; z=a/kon; XZ=a*xX/koff
        T,_,_=Fm.decoy_totals(xf,X,a,kon,koff)
        print(f'  design: kon={kon*1e9:.3g}/M/s koff={koff:.3g} Kd={koff/kon:.3g} nM Ztot={z+XZ:.0f} nM bound={XZ/(xX+XZ):.4f} eff totals={ {k:round(v) for k,v in T.items()} }')
