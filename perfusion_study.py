"""Dynamic Modeling and Performance Analysis of Monoclonal Antibody Production.

Run: python perfusion_study.py
Requires Python 3.10+, NumPy, SciPy and Matplotlib.
Install: python -m pip install numpy scipy matplotlib

All paths are relative to the working directory. The optional --output PATH
selects a different destination. Run with --help for the economic inputs.
The separate Monte Carlo comparison and Wang's experimental panels are
outside this deterministic analysis. No input files are required.
"""
from argparse import ArgumentParser
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")  # File output also works on computers without a display.
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp

# Time in days, V in L, X in billions of cells/L, S, W and P in g/L.
DAYS, STEP, VVD, TARGET, FEED = 20.0, 0.002, 2.0, 40.0, 20.0
INITIAL = (10., 4., .2, 0.)
# The same order is used by rates() and the one-at-a-time parameter tests.
PARAMETERS = dict(mu_max_S=.6673, mu_max_W=.0100, mu_d_max_S=.2801,
                  mu_d_max_W=.0508, K_I_W=7.6438, K_I_S=1.0545,
                  K_S=.3116, K_W=1.3188, K_d_W=.9661, K_d_S=.1928,
                  Y_X_S=1.4858, m_S=.1852, Y_P_XA=.0099, Y_P_XB=.0072,
                  Y_W_S=1.2224, Y_X_W=.6791)
NOMINAL = tuple(PARAMETERS.values())
KPI = ['productivity_g_L_day','medium_efficiency_g_L','yield_g_g',
       'mean_X','mean_S','mean_W','mean_P']


def rates(s, w, params=NOMINAL):
    """Specific rates for either scalar inputs or parallel scenarios."""
    (a,b,c,d,iw,is_,ks,kw,kdw,kds,yxs,ms,ypa,ypb,yws,yxw) = params
    u = a*s/(ks+s)*iw/(iw+w)
    v = b*w/(kw+w)*is_/(is_+s)
    net = u+v-c*kds/(kds+s)-d*w/(kdw+w)
    qs = u/yxs + ms*s/(ks+s)            # Substrate-limited maintenance
    qw = yws*(u/a)*(u/yxs) - v/yxw     # S-driven production minus uptake
    qp = (u+v)*ypa + ypb               # Gross growth plus constant production
    return net, qs, qw, qp


def rk4(f, z, h):
    """Advance a state array one step. Reevaluate the controller at each stage."""
    a = f(z)
    b = f(z+h*a/2)
    c = f(z+h*b/2)
    d = f(z+h*c)
    return z+h*(a+2*b+2*c+d)/6


def simulate(r, h=STEP, eta_s=1., eta_w=0., volume=1., initial=INITIAL,
             params=NOMINAL, keep=0):
    """Integrate constant-volume scenarios together, retaining selected histories.

    Each row is a separate run. Flows are expressed per unit volume. Multiply
    by volume for cumulative masses and liquid volumes. The last four states
    integrate concentrations to compute time averages including startup.
    """
    r = np.atleast_1d(r).astype(float)
    n = len(r)
    volume = np.broadcast_to(volume, (n,))
    params = np.broadcast_to(params, (n,16)).T
    steps = round(DAYS/h)
    if not np.isclose(steps*h, DAYS) or np.any(volume <= 0):
        raise ValueError("Check time grid and working volumes.")
    for fraction in (r, eta_s, eta_w):
        if np.any((np.asarray(fraction)<0) | (np.asarray(fraction)>1)):
            raise ValueError("Recycle and recovery fractions must be in [0,1].")
    z = np.zeros((n,11))
    z[:,:4] = initial
    hist = np.empty((steps+1,keep,4))
    hist[0] = z[:keep,:4]

    def rhs(y):
        x,s,w,p = y[:,:4].T
        mu,qs,qw,qp = rates(s,w,params)
        bleed = np.where(x>=TARGET, np.clip(mu,0,VVD), 0.)
        harvest = VVD-bleed
        recycle = r*harvest
        fresh = VVD-recycle
        return np.column_stack((
            (mu-bleed)*x,
            FEED*fresh+recycle*eta_s*s-VVD*s-qs*x,
            recycle*(1-eta_w)*w-VVD*w+qw*x,
            qp*x-VVD*p,
            harvest*p*volume, fresh*volume, qs*x*volume,
            x,s,w,p))

    for i in range(steps):
        z = rk4(rhs,z,h)
        if not np.isfinite(z).all() or z[:,:4].min() < -1e-9:
            raise ArithmeticError(f"Invalid concentrations at step {i+1}.")
        if keep:
            hist[i+1] = z[:keep,:4]
    m,u,g = z[:,4:7].T
    k = np.column_stack((m/(DAYS*volume), m/u, m/g, z[:,7:]/DAYS))
    return z,k,hist


def write(folder, name, header, rows):
    with (folder/(name+'.csv')).open('w',newline='',encoding='utf-8') as stream:
        writer = csv.writer(stream)
        writer.writerow(header)
        writer.writerows(rows)


def save(folder, name):
    plt.tight_layout()
    plt.savefig(folder/(name+'.png'),dpi=240,bbox_inches='tight')
    plt.close()


def screen(folder):
    """Table 3, Table 4 and Appendices B-C. All changes use the recycle base."""
    n = 51
    r = np.full(n,.5)
    r[0] = 0.
    es,ew = np.ones(n),np.zeros(n)
    params = np.tile(NOMINAL,(n,1))
    init = np.tile(INITIAL,(n,1))
    vol = np.ones(n)
    labels = ['conventional','recycle']
    for j,name in enumerate(PARAMETERS):
        params[2+2*j:4+2*j,j] *= [1.1,.9]
        labels.extend([name+' +10%', name+' -10%'])
    es[34:38] = [.75,.5,.25,0]
    ew[38:42] = [.25,.5,.75,1]
    labels += [f'eta_S={i}' for i in es[34:38]] + [f'eta_W={i}' for i in ew[38:42]]
    for j,symbol in enumerate('XSW'):
        init[42+2*j:44+2*j,j] *= [1.1,.9]
        labels.extend([symbol+'0 +10%',symbol+'0 -10%'])
    init[48,3] = .01  # A relative perturbation at zero would have no effect.
    vol[49:] = [1.1,.9]
    labels += ['P0 +0.01 g/L','V0 +10%','V0 -10%']
    args = dict(eta_s=es,eta_w=ew,volume=vol,initial=init,params=params)
    z,k,hist = simulate(r,keep=2,**args)
    fine = simulate(r,h=STEP/2,**args)[1]
    print('Maximum KPI change after step refinement (%)',100*np.max(abs(fine/k-1)))
    np.testing.assert_allclose(z[:2,4],[6.856895,6.733480],atol=2e-6)
    np.testing.assert_allclose(k[49:],k[[1,1]],rtol=1e-9)
    change = 100*(k/k[1]-1)
    names = ['X','S','W','P','P_harvest_g','fresh_L','S_consumed_g']
    write(folder,'screen',['case']+names+KPI+['pct_'+i for i in KPI],
          ([labels[i],*z[i,:7],*k[i],*change[i]] for i in range(n)))
    sens = (k[2:34:2]-k[3:34:2])/(.2*k[1])
    write(folder,'sensitivities',['parameter']+KPI,
          ([name,*row] for name,row in zip(PARAMETERS,sens)))
    t = np.linspace(0,DAYS,len(hist))
    write(folder,'trajectories',['day']+[a+b for a in ['conventional_','recycle_']
          for b in 'XSWP'],np.column_stack((t,hist.reshape(len(t),8))))
    fig,axes = plt.subplots(2,2,figsize=(10,7),sharex=True)
    for j,ax in enumerate(axes.flat):
        ax.plot(t,hist[:,0,j],label='Conventional')
        ax.plot(t,hist[:,1,j],'--',label='50% recycle')
        ax.set(xlabel='Day',ylabel=['X (10⁹ cells/L)','S (g/L)','W (g/L)','P (g/L)'][j])
        ax.legend()
    save(folder,'species')
    order = np.argsort(abs(sens[:,0]))[-8:]
    plt.figure(figsize=(8,5))
    for offset,idx,label in [(-.18,2,'+10%'),(.18,3,'−10%')]:
        plt.barh(np.arange(8)+offset,change[idx+2*order,0],.34,label=label)
    plt.yticks(range(8),np.array(list(PARAMETERS))[order])
    plt.xlabel('Change in productivity (%)')
    plt.legend()
    save(folder,'tornado')
    limit = abs(sens).max()
    plt.figure(figsize=(10,8))
    plt.imshow(sens,cmap='RdBu_r',vmin=-limit,vmax=limit,aspect='auto')
    plt.colorbar(label='Normalized sensitivity')
    plt.yticks(range(16),list(PARAMETERS))
    plt.xticks(range(7),['Π','E','P/S','Mean X','Mean S','Mean W','Mean P'])
    for i,j in np.ndindex(sens.shape):
        plt.text(j,i,f'{sens[i,j]:.2f}',ha='center',va='center',
                 color='white' if abs(sens[i,j])>.6*limit else 'black')
    save(folder,'heatmap')
    plt.figure()
    plt.plot([0,25,50,75,100],change[[1,38,39,40,41],0],'o-',label='W removal')
    plt.plot([0,25,50,75,100],change[[37,36,35,34,1],0],'s-',label='S recovery')
    plt.xlabel('Efficiency (%)')
    plt.ylabel('Productivity change (%)')
    plt.legend()
    save(folder,'conditioning')
    combos = []
    for h in (STEP,.0005):
        zz,kk,_ = simulate([.5]*4,h, np.array([1,.8,1,.8]),np.array([0,0,.9,.9]))
        for i,pair in enumerate([(1,0),(.8,0),(1,.9),(.8,.9)]):
            combos.append([h,*pair,*kk[i,:2],*zz[i,4:6]])
    write(folder,'combined',['h','eta_S','eta_W',*KPI[:2],'P_g','fresh_L'],combos)


def verify_fedbatch(folder):
    """Compare RK4 on extensive balances with LSODA on concentrations."""
    flow = .1
    def mass_rhs(m):
        x,s,w,p = m[:4]/m[4]
        mu,qs,qw,qp = rates(s,w)
        return np.array([mu*m[0],flow*FEED-qs*m[0],qw*m[0],qp*m[0],flow])

    def concentration_rhs(t,y):
        x,s,w,p,v = y
        mu,qs,qw,qp = rates(s,w)
        dilution = flow/v
        return [(mu-dilution)*x, dilution*(FEED-s)-qs*x,
                qw*x-dilution*w, qp*x-dilution*p,flow]

    t = np.linspace(0,DAYS,round(DAYS/STEP)+1)
    mass = np.empty((len(t),5))
    mass[0] = [*INITIAL,1.]
    for i in range(len(t)-1):
        mass[i+1] = rk4(mass_rhs,mass[i],STEP)
    mass[:,:4] /= mass[:,4,None]
    benchmark = solve_ivp(concentration_rhs,(0,DAYS),mass[0],t_eval=t,
                          method='LSODA',rtol=1e-12,atol=1e-14)
    if not benchmark.success:
        raise RuntimeError(benchmark.message)
    ref = benchmark.y.T
    err = np.max(abs(mass-ref),axis=0)/np.max(abs(ref),axis=0)
    print('Fed-batch relative maximum norms (X S W P V)',err)
    np.testing.assert_allclose(mass,ref,rtol=1e-6,atol=1e-9)
    write(folder,'fedbatch',['day']+['RK4_'+i for i in 'XSWPV']+
          ['LSODA_'+i for i in 'XSWPV'], np.column_stack((t,mass,ref)))


def verify_steps(folder):
    """A scalar implementation avoids array overhead for the million-step run."""
    def rhs(y):
        x,s,w,p = y
        mu,qs,qw,qp = rates(s,w)
        bleed = min(VVD,max(0.,mu)) if x>=TARGET else 0.
        return (mu-bleed)*x, VVD*(FEED-s)-qs*x, qw*x-VVD*w, qp*x-VVD*p

    def advance(y,k,dt):
        return tuple(a+dt*b for a,b in zip(y,k))

    def trajectory(n):
        # Store only common nodes for the reference to limit memory use.
        stride = max(1,n//10000)
        h = DAYS/n
        y = INITIAL
        result = [y]
        for i in range(n):
            a = rhs(y)
            b = rhs(advance(y,a,h/2))
            c = rhs(advance(y,b,h/2))
            d = rhs(advance(y,c,h))
            y = tuple(v+h*(i1+2*i2+2*i3+i4)/6 for v,i1,i2,i3,i4 in zip(y,a,b,c,d))
            if (i+1)%stride==0:
                result.append(y)
        return np.array(result)

    ref = trajectory(1_000_000)
    rows = []
    fig,axes = plt.subplots(1,2,figsize=(11,4))
    for n in (200,2000,10000):
        y = trajectory(n)
        exact = ref[::10000//n]
        maximum = 100*abs(y[:,0]-exact[:,0]).max()/ref[:,0].max()
        endpoint = abs(y[-1]/exact[-1]-1)
        rows.append([n,DAYS/n,y[-1,0],maximum,*endpoint])
        axes[0].plot(np.linspace(0,DAYS,n+1),y[:,0],label=f'h={DAYS/n:g}')
    slope = np.polyfit(np.log(np.array(rows)[:,0]),np.log(np.array(rows)[:,3]),1)[0]
    print('Slope of log maximum X error against log N:',slope)
    write(folder,'step_check',['N','h','X_final','X_relative_max_pct']+
          ['endpoint_relative_'+a for a in 'XSWP'],rows)
    axes[0].plot(np.linspace(0,DAYS,len(ref)),ref[:,0],'k--',label='Reference')
    axes[0].set(xlim=(2.92,3.32),ylim=(38,40.6),xlabel='Day',ylabel='X (10⁹ cells/L)')
    axes[0].legend()
    axes[1].loglog(np.array(rows)[:,0],np.array(rows)[:,3],'o-')
    axes[1].set(xlabel='Step count N',ylabel='Relative maximum error in X (%)')
    save(folder,'step_check')


def optimize(folder,prices,cap):
    """Compare each r with r=0 at the same h. Prices are optional, never assumed."""
    ratios = np.unique(np.r_[np.arange(0,951,1)*10,7811,7812,7813])/10000
    for h in (STEP,.001,.0005):
        r = ratios if h==STEP else np.array([0,.75,.78,.781,.7811,.7812,.7813,.782])
        z,k,_ = simulate(r,h)
        mass,fresh = z[:,4:6].T
        loss = 1-mass/mass[0]
        saved = fresh[0]-fresh
        lost = mass[0]-mass
        feasible = loss<.05
        threshold = np.divide(saved,lost,out=np.full_like(saved,np.nan),where=lost>0)
        cols = ['r','P_g','fresh_L','productivity','efficiency','loss_pct',
                'saved_L','lost_g','break_even_L_g','feasible']
        data = [r,mass,fresh,k[:,0],k[:,1],100*loss,saved,lost,threshold,feasible]
        if prices:
            cm,cr,cp = prices
            value = (cm-cr)*saved-cp*lost
            if cap is not None:
                feasible &= cp*lost<=cap
            cols.append('incremental_value')
            data.append(value)
            if h==STEP:
                best = np.argmax(np.where(feasible,value,-np.inf))
                print('Best economic ratio on sampled grid',r[best],'benefit',value[best])
        write(folder,'recycle_h_'+str(h),cols,zip(*data))
        print('h',h,'highest sampled feasible ratio',max(r[feasible]))
        if h==STEP:
            mask = (r>=.75)&(r<=.8)
            plt.plot(100*r[mask],100*loss[mask],color='#3276b5')
            plt.axhline(5,color='#d99045',ls='--',label='5% limit')
            plt.xlabel('Recycle ratio (%)')
            plt.ylabel('Productivity loss (%)')
            plt.legend()
            save(folder,'boundary')


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=Path('perfusion_results'))
    parser.add_argument('--prices',nargs=3,type=float,metavar=('CM','CR','CP'),
                        help='Medium cost/L, return cost/L, product value/g in the same currency')
    parser.add_argument('--cap',type=float,help='Optional maximum revenue loss per run')
    args = parser.parse_args()
    if args.prices and min(args.prices)<0:
        parser.error('Prices must be nonnegative.')
    if args.cap is not None and (not args.prices or args.cap<0):
        parser.error('A nonnegative cap requires prices.')
    args.output.mkdir(exist_ok=True,parents=True)
    verify_steps(args.output)
    verify_fedbatch(args.output)
    screen(args.output)
    optimize(args.output,args.prices,args.cap)
    print('Finished. Results in',args.output.resolve())
