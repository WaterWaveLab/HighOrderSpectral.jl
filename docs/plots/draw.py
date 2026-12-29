# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
"""Draw the four diagrams and all measurement panels from the published tables."""
import sys
from style import docs, hs, curve, save, np, plt


def diagram(height):
    fig, ax = plt.subplots(figsize=(hs.WIDTH, height))
    ax.set(xlim=(0, 10), ylim=(0, 4))
    ax.set_axis_off()
    return fig, ax


def note(ax, x, y, text, c=hs.INK, **opts):
    ax.text(x, y, text, ha='center', va='center', color=c, **opts)


def arrow(ax, a, b, c=hs.SLATE, kind='->'):
    ax.annotate('', b, a, arrowprops=dict(arrowstyle=kind, color=c, lw=1.1,
                                          shrinkA=0, shrinkB=0))


def diagrams():
    fig, ax = diagram(2.65)
    x = np.linspace(.72, 8.2, 250)
    z = 2.46+.68*np.cos(2*np.pi*(x-4.46)/7.48)
    ax.fill_between(x, .48, z, color=hs.TEAL, alpha=.09)
    ax.plot(x, z, color=hs.NAVY, lw=1.9)
    ax.hlines(.48, .72, 8.2, color=hs.SLATE, lw=2)
    ax.hlines(2.46, .72, 8.95, color=hs.SLATE, ls='--', lw=.8)
    ax.vlines([.72, 8.2], .48, 1.78, color=hs.TEAL, ls=':')
    ax.hlines([1.78, 3.14], [8.2, 4.46], [9.35, 9.35], color=hs.MIST, ls=':')
    arrow(ax, (.28, 1.7), (.28, 3.6))
    note(ax, .28, 3.85, '$z$')
    for x, t, top, bottom in [(1.2,'d',2.46,.48),(4.46,'H',3.14,.48),(9.1,'H_w',3.14,1.78)]:
        arrow(ax,(x,bottom),(x,top),kind='<->')
        note(ax,x+.38,(top+bottom)/2,'$'+t+'$')
    note(ax,6.8,1.25,'periodic cell',hs.TEAL)
    note(ax,4.46,3.7,r'$z=\eta(x,t),\quad \phi=\psi$',hs.NAVY)
    note(ax,4.46,.14,'impermeable bed')
    note(ax,.72,.14,'$0$')
    note(ax,8.2,.14,'$L$')
    save(fig,'surface-geometry','One periodic water column',
         'Depth runs from bed to still water. The local column ends at the surface. Wave height runs from trough to crest.')

    fig, ax = diagram(2.35)
    note(ax,1.4,3.68,'trace order')
    note(ax,4.65,3.68,'vertical derivatives')
    note(ax,8.35,3.68,'products in the rates')
    for j in range(3):
        y=2.86-j*.82
        note(ax,1.4,y,f'$A_{j+1}$',hs.NAVY)
        for k in range(3-j):
            note(ax,3.1+1.55*k,y,f'$E_{k+1}A_{j+1}$',hs.SERIES[j])
    ax.axvline(7.05, .19,.82, color=hs.MIST)
    note(ax,8.35,2.86,r'$w_1$',hs.NAVY)
    note(ax,8.35,2.04,r'$w_2,\ w_1^2$',hs.WINE)
    note(ax,8.35,1.22,r'$w_3+s w_1,\ w_1 w_2$',hs.TEAL)
    note(ax,5,.33,r'Squaring the whole sum also keeps $w_2^2,\ 2w_1w_3,\ \ldots$',hs.SLATE)
    save(fig,'degree-triangle','Cubic derivative triangle',
         'Each new flat trace needs one fewer vertical derivative. Products of degree four and above separate the two truncations.')

    fig, ax = diagram(2.4)
    note(ax,5,3.77,'An intermediate harmonic can return',hs.NAVY)
    for j, t in enumerate(('$+4$','$+8$','$+4$')):
        x=1.45+j*3.55
        note(ax,x,2.85,t,(hs.WINE if j==1 else hs.NAVY),fontsize=14)
        if j<2:
            arrow(ax,(x+.5,2.85),(x+3,2.85))
            note(ax,x+1.75,3.18,('$+4$' if j==0 else '$-4$'))
    ax.axhline(2.15,.04,.96,lw=.8,color=hs.MIST)
    for y,n in [(1.54,8),(.76,9)]:
        note(ax,1.2,y,str(n)+' nodes')
        for k in range(-4,5):
            x=3.2+.74*(k+4)
            ax.plot(x,y,'s' if abs(k)==4 else 'o',color=hs.WINE if n==8 and abs(k)==4 else hs.NAVY,ms=5)
            if n==9:
                note(ax,x,.27,str(k))
        note(ax,5.95,y+.3,'one endpoint cosine' if n==8 else 'independent signs',hs.WINE if n==8 else hs.NAVY)
    save(fig,'returning-mode','Return and endpoint identification',
         'The product at eight can feed four. Sampling on eight nodes identifies plus and minus four, whereas nine nodes separate them.')

    fig, ax = diagram(2.1)
    arrow(ax,(.38,.95),(9.7,.95))
    for x in (1.,2.1,3.8,5.,6.8,8.75):
        ax.plot(x,.95,'o',color=hs.NAVY,ms=5)
    ax.vlines(3.8,.68,3.02,color=hs.WINE,ls='--')
    note(ax,3.8,.32,'pause',hs.WINE)
    note(ax,3.8,3.57,'state, clock, controller and history',hs.WINE)
    note(ax,8,.32,'physical time')
    x=np.linspace(1,9,160)
    ax.plot(x,1.38+1.27*(1-np.exp(-((x-1)/3)**4)),color=hs.TEAL,lw=1.5)
    note(ax,1.68,2.3,'adjustment',hs.TEAL)
    note(ax,7.15,1.85,'continued run',hs.NAVY)
    save(fig,'checkpoint-clock','Restart during adjustment',
         'The restored stepper continues the original ramp on the same physical clock. Dots denote accepted times.')


def panels(n=1, height=None):
    fig, a = plt.subplots(n, 1, figsize=(hs.WIDTH, height or (2.88 if n==1 else 4.1)),
                          layout='constrained', squeeze=False)
    for ax in a.flat:
        hs.grid(ax)
        ax.margins(x=.035, y=.12)
    return fig, a[:,0]


def read(key):
    return np.genfromtxt(docs/'data'/(key+'.csv'), skip_header=1, names=True, delimiter=',').view(np.recarray)


def finish(fig, key, title, desc, cols=3):
    if cols:
        fig.legend(loc='outside upper center',ncol=cols,frameon=False)
    save(fig,key,title,desc)


def space():
    a=read('one-period')
    fig,(ax,bx)=panels(2)
    b=a[a.order==3]
    curve(ax,0,b.x_over_L,b.initial,'Initial profile',5)
    curve(ax,1,b.x_over_L,b.returned,'Return at order 3',6)
    for j,m in enumerate([3,5,7]):
        b=a[a.order==m]
        curve(bx,j,b.x_over_L,1e5*b.residual,f'Change at order {m}',5+j)
    ax.set(ylabel='Elevation')
    bx.set(xlabel='$x/L$',ylabel=r'Change $\times 10^5$')
    finish(fig,'one-period','One circuit of a Stokes wave',
           'The profiles overlap. The signed difference below separates orders three, five and seven.', 2)

    a=read('nyquist-pair')
    fig,axs=panels(2,3.55)
    for i,n in enumerate((8,9)):
        b=a[a.nodes==n]
        for j,y in enumerate((b.cosine,b.sine)):
            curve(axs[i],j,b.x_over_L,y,('Cosine','Sine')[j] if i==0 else '_')
        axs[i].set(ylabel=f'{n} nodes', xlim=(-.03,1))
    axs[1].set(xlabel='$x/L$')
    finish(fig,'nyquist-pair','Two samples of harmonic four',
           'The sine vanishes at every node of the even grid. Lines connect samples only.')

    a=read('alias-energy')
    fig,(ax,)=panels()
    curve(ax,0,a.time/np.pi,a.exact,'Exact projection',20)
    curve(ax,1,a.time/np.pi,a.sampled,'Three nodes',20)
    ax.set(xlabel=r'$t/\pi$',ylabel='Relative energy')
    finish(fig,'alias-energy','Aliasing changes the energy',
           'For initial potential amplitude one, the three-node energy reaches four times the initial value.')

    a=read('transform-work')
    fig,axs=panels(2,3.68)
    for j,ax in enumerate(axs):
        b=a[a.dimensions==j+1]
        for i,v in enumerate((b.forward,b.inverse,b.total)):
            curve(ax,i,b.order,v,['Forward','Inverse','Predicted sum'][i] if not j else '_')
        ax.set(ylabel=f'Count ({j+1}D)',xticks=np.arange(1,9))
    axs[1].set(xlabel='Order')
    finish(fig,'transform-work','Work per West derivative',
           'The increasing triangle of inverse transforms accounts for the quadratic term.')

    a=read('solitary-transit')
    fig,axs=panels(2)
    for j,L in enumerate((32,64)):
        b=a[a.length==L]
        for i,v in enumerate((b.initial,b.residual*1e7)):
            curve(axs[i],j,b.position,v,f'$L/d={L}$' if i==0 else '_',12+j)
    axs[0].set(ylabel='Elevation / depth')
    axs[1].set(xlabel='Distance from centre / depth',ylabel=r'Change $\times 10^7$')
    finish(fig,'solitary-transit','Repetition of a solitary pulse',
           'Upper curves share one length scale. Lower curves subtract the initial pulse after a transit.')

    a=read('sidebands')
    fig,(ax,)=panels()
    for j,n in enumerate((129,193)):
        b=a[a.nodes==n]
        for i,v in enumerate((b.lower,b.upper)):
            curve(ax,j*2+i,b.periods,v,f'Mode {7+2*i}, {n} nodes',7+j*2+i)
    ax.set(xlabel='Carrier periods',ylabel='Relative amplitude')
    finish(fig,'sidebands','Modulation of a periodic train',
           'The two sideband amplitudes are divided by the initial carrier amplitude.',2)


def fields():
    a=read('directional-sea')
    fig,axs=panels(3,5.35)
    limit=max(abs(a.long_crested).max(),abs(a.directional).max())
    for ax,v,label in zip(axs,(a.long_crested,a.directional),('Long crests','Spreading exponent four')):
        ax.grid(False)
        field=ax.imshow(v.reshape(17,65),extent=(-.5/65,1-.5/65,-.5/17,1-.5/17),
                        origin='lower',aspect='auto',interpolation='nearest',
                        cmap=hs.SIGNED_COLORMAP,vmin=-limit,vmax=limit)
        ax.set(ylabel='$y/L_y$',title=label)
    axs[1].set(xlabel='$x/L_x$')
    fig.colorbar(field,ax=list(axs[:2]),label='Elevation',pad=.03)
    b=a[a.variance_fraction>0]
    assert np.isclose(b.variance_fraction.sum(),1)
    axs[2].grid(False)
    m=axs[2].scatter(b.kx,b.ky,c=b.variance_fraction*100,cmap=hs.DENSITY_COLORMAP,
                     marker='s',s=34,linewidth=.22,edgecolor=hs.SLATE,vmin=0)
    axs[2].set(xlabel=r'$k_x$',ylabel=r'$k_y$',title='Directional variance by mode')
    fig.colorbar(m,ax=axs[2],label='Share (%)',pad=.03)
    finish(fig,'directional-sea','One variance and two directional laws',
           'The long crests are parallel to the transverse axis. Directional spreading breaks their transverse uniformity.',0)

    a=read('adjustment')
    fig,(ax,)=panels()
    curve(ax,0,a.duration,a.fluctuating,'Fluctuating')
    curve(ax,1,a.duration,a.bound,'Bound')
    ax.set(xlabel='Adjustment duration / period',yscale='log',xticks=[0,2,4],ylabel='Score over periods 18 to 24')
    finish(fig,'adjustment','Free and bound responses',
           'The late fluctuation score falls rapidly under adjustment. The coherent part stays finite.')

def time():
    a=read('step-resonance')
    fig,(ax,)=panels(height=3.25)
    x=1e6*a.detuning/(2*np.pi)
    for i,(v,g,label) in enumerate(zip((a.lawson4,a.cash_karp,a.etd4),(.36475,.06050,.21268),
                                       ('Lawson RK4','Cash–Karp','ETDRK4'))):
        curve(ax,i,x,1e4*v,label,6+i)
        # The crosses are first-order predictions at exact tuning.
        ax.plot(0,10*g,'x',color=hs.SERIES[i],ms=9,mew=1.3)
    ax.set(xlabel=r'Offset in $\Delta t/P$ (millionths)',ylabel=r'$(\rho-1)\times 10^4$')
    finish(fig,'step-resonance','One-step spectral radius',
           'At exact tuning the crosses show the predicted excess radius. All three radii increase in a narrow interval.')

    a=read('method-work')
    fig,(ax,bx)=panels(2,4.35)
    for j,label in enumerate(('Cash–Karp','ETDRK43','ETDRK54')):
        b=a[a.method==j+1]
        curve(ax,j,b.transforms,b.relative_error,label)
        curve(bx,j,b.rtol,b.rejected,'_')
    ax.axhline(a.reference_change[0],color=hs.SLATE,lw=1,ls=':',label='Reference change')
    ax.set(xscale='log',yscale='log',xlabel='Real transforms',ylabel='Relative elevation error')
    bx.set(xscale='log',xlabel='Relative tolerance',ylabel='Rejected trials')
    bx.invert_xaxis()
    bx.yaxis.get_major_locator().set_params(integer=True)
    finish(fig,'method-work','Work at a common end time',
           'The three methods are compared to a tighter calculation on the same Fourier space. The lower panel counts rejected trials.',2)

    a=read('return-phase')
    fig,(ax,bx)=panels(2)
    curve(ax,0,a.linear_periods,a.outward,'Outward')
    curve(bx,1,a.linear_periods,a.returned,'Return')
    curve(bx,2,a.linear_periods,a.neutral_prediction,'From energy change')
    ax.set(ylabel='Outward phase (rad)')
    bx.set(xlabel='Linear periods',ylabel='Return phase (rad)')
    finish(fig,'return-phase','Phase and energy tests',
           'The outward error and return angle use separate scales. The second panel tests a prediction from the speed change.')

    a=read('ripple-gain')
    fig,(ax,bx)=panels(2,4.65)
    b=a[a.harmonic==64]
    curve(ax,0,b.cutoff,b.gain,'_')
    ax.set(yscale='log',xlabel='Last retained harmonic',ylabel='Gain after two periods',
           title='Gain across cutoffs 120 to 192')
    for j,k in enumerate((128,192)):
        b=a[a.cutoff==k]
        curve(bx,j,b.harmonic,b.amplitude,f'Cutoff {k}',8+j)
    bx.set(yscale='log',xlabel='Harmonic',ylabel='Relative amplitude',
           title='Final spectrum for two cutoffs')
    bx.legend(loc='upper right',frameon=False)
    finish(fig,'ripple-gain','Moving the band around harmonic 112',
           'The perturbation and physical interval stay fixed as the upper band edge moves. The lower plot resolves the final spectrum.',0)

    a=read('precision-floor')
    fig,(ax,)=panels()
    curve(ax,0,a.order,a.float64,'Float64')
    curve(ax,1,a.order,a.double64,'Double64')
    ax.set(yscale='log',xlabel='Order',ylabel='Relative flux residual',xticks=a.order)
    finish(fig,'precision-floor','Flux on harmonics one to thirty-two',
           'At large order the residual grows in ordinary precision while the higher precision curve still falls.')

if __name__ == '__main__':
    diagrams()
    if '--schematics' not in sys.argv:
        space()
        fields()
        time()
