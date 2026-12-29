# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
"""Draw the tutorial experiments from the temporary tables of tutorials.jl."""
from pathlib import Path
import sys

from style import check_layout, docs, hs, np, plt, save
from anim_helper import fig_to_rgb, save_gif
from matplotlib.colors import BoundaryNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

DATA = Path(sys.argv[1])
TICKS = (0, .25, .5, .75, 1)
SPACE = r'Position $x/L$'
TRAIN, ORDER, PAIR, SEA = 'train-motion', 'order-motion', 'step-encounter', 'sea-passage'


def read(name):
    return np.genfromtxt(DATA / (name + '.csv'), delimiter=',', skip_header=1,
                         names=True).view(np.recarray)


def stroke(i, markers=False):
    style = hs.series(i)
    if not markers:
        style['marker'] = 'None'
    return style


def wave(ax, y, i=0, *, water=False, **kwargs):
    # Close the drawing at the periodic boundary without adding a grid node.
    x = np.linspace(0, 1, len(y)+1)
    z = np.r_[y, y[0]]
    if water:
        ax.fill_between(x, ax.get_ylim()[0], z, color=hs.TEAL, alpha=.13, lw=0)
    ax.plot(x, z, lw=1.65, **stroke(i), **kwargs)


def level(ax):
    ax.axhline(0, color=hs.SLATE, lw=.7, ls=':', zorder=1)


def pair(height=2.55):
    return plt.subplots(1, 2, figsize=(hs.WIDTH, height), layout='constrained')


def stokes():
    a = read('train')
    b = read('harmonics')
    fig, (ax, bx) = pair()
    y = a.eta[a.t == 0]
    ax.set(xlim=(-.025, 1.025), ylim=(-.13, .13), xticks=TICKS, xlabel=SPACE,
           ylabel=r'Elevation $\eta$')
    hs.panel(ax, '(a) One wavelength')
    level(ax)
    wave(ax, y, water=True)
    ax.plot(a.x[:len(y):10], y[::10], ls='none', color=hs.NAVY,
            marker='o', mfc='white', ms=3.2, clip_on=False)
    bx.set(yscale='log', xticks=[1, 4, 8, 12, 16], xlabel=r'Harmonic $k$',
           ylabel=r'Amplitude $2|\widehat{\eta}_k|$', ylim=(6e-17, 1),
           yticks=10.**np.arange(-16, 1, 4))
    hs.panel(bx, '(b) Harmonics of the train')
    hs.grid(bx)
    bx.plot(b.k, b.amplitude, **stroke(0, True))
    save(fig, 'train-profile', 'The initial travelling wave',
         'The Fourier curve passes through 33 surface samples. Each successive '
         'harmonic is smaller, with the fundamental just below 0.1.')

    a = read('momentum')
    fig, (ax, bx) = pair(2.86)
    hs.panel(ax, '(a) Samples of the sine')
    hs.panel(bx, '(b) Momentum per unit length')
    ax.set(xlim=(-.025, 1), ylim=(-1.15, 1.15), xticks=TICKS,
           xlabel=SPACE, ylabel=r'$\sin(4x)$')
    bx.set(xlim=(-.35, 10.35), xlabel=r'Time $10^3 t$',
           ylabel=r'$10^3\,\Delta I/L$', ylim=(-1.03, .12))
    for i, n in enumerate((9, 8)):
        x = np.arange(n)/n
        ax.plot(x, np.sin(8*np.pi*x), **stroke(i, True), label=f'{n} nodes')
        s = a[a.n == n]
        bx.plot(1e3*s.t, 1e3*s.change, **stroke(i, True), markevery=10)
    fig.legend(loc='outside upper center', ncol=2)
    save(fig, 'train-momentum', 'Losing the fourth sine',
         'On eight nodes the sine vanishes and momentum decreases. On nine nodes '
         'the sine survives and the momentum change stays near zero.')


def order():
    a = read('cubic')
    fig, (ax, bx) = pair(2.85)
    hs.panel(ax, '(a) Initial fields')
    hs.panel(bx, '(b) Cubic elevation rate')
    for panel in (ax, bx):
        panel.set(xlim=(0, 1), xticks=TICKS, xlabel=SPACE)
        level(panel)
    ax.set(ylim=(-.31, .31))
    wave(ax, a.eta, label=r'Elevation $\eta$')
    wave(ax, a.psi, 1, label=r'Potential $\psi$')
    bx.set(ylabel=r'$\partial_t\eta$')
    wave(bx, a.rate, 2, label=r'Rate $\partial_t\eta$')
    fig.legend(loc='outside upper center', ncol=3)
    save(fig, 'order-input', 'A cubic evaluation on one period',
         'A single elevation crest and three oscillations of potential generate '
         'a nonuniform elevation rate with zero mean.')

    a = read('errors')
    fig, ax = plt.subplots(figsize=(hs.WIDTH, 2.85))
    ax.set(xlabel=r'Fraction of a circuit $t/T$', xlim=(0, 1.015), xticks=TICKS,
           yscale='log', ylabel='Relative elevation error')
    hs.grid(ax)
    for i, m in enumerate((3, 5, 7)):
        ax.plot(a.t[1:], a[f'm{m}'][1:], **stroke(i, True), markevery=(3, 4),
                label=rf'$M={m}$')
    fig.legend(loc='outside upper center', ncol=3)
    save(fig, 'order-error', 'One translation at three orders',
         'Each curve compares the 33-node wave with the prescribed translation. '
         'The errors at the end of one circuit decrease by about two orders '
         'of magnitude at each increase of two in amplitude order.')


def integrators():
    a = read('pair')
    fig, axes = pair(2.48)
    for i, (ax, values, factor, title) in enumerate(zip(
            axes, (a.k1, a.k2), (1e3, 1e6), ('(a) Carrier', '(b) Bound harmonic'))):
        hs.panel(ax, title)
        ax.set(xlim=(-.025, 1.025), xticks=np.arange(6)/5, xlabel=SPACE,
               ylabel=(r'$10^3\eta_1$', r'$10^6\eta_2$')[i])
        level(ax)
        wave(ax, factor*values, i)
        ax.plot(a.x[::66], factor*values[::66], ls='none', color=hs.SERIES[i],
                marker=hs.MARKERS[i], mfc='white', ms=5, clip_on=False)
        ax.margins(y=.16)
    save(fig, 'step-train', 'Two components on five nodes',
         'Circles and squares show the five samples of the carrier and the '
         'bound second harmonic. The panels use different elevation scales.')

    a = read('radii')
    fig, ax = plt.subplots(figsize=(hs.WIDTH, 2.63))
    methods = ['Lawson RK4', 'Cash–Karp', 'ETDRK4']
    pos = np.arange(len(methods))
    ax.set(yticks=pos, yticklabels=methods, ylim=(2.45, -.45),
           xlim=(-.15, 4), xlabel=r'Excess spectral radius $10^4(\rho-1)$')
    ax.axvline(0, color=hs.MIST, lw=.8, zorder=0)
    ax.hlines(pos, 1e4*a.short, 1e4*a.tuned, color=hs.MIST, lw=2)
    for i, (radius, label) in enumerate(((a.short, r'Short step $P/32$'),
                                          (a.tuned, r'Resonant step $h_{\rm res}$'))):
        ax.plot(1e4*radius, pos, ls='none', marker=hs.MARKERS[i], ms=7, mew=1.6,
                color=hs.SERIES[i], mfc='white', label=label)
    fig.legend(loc='outside upper center', ncol=2)
    save(fig, 'step-growth', 'Amplification by one step in the moving frame',
         'All three maps have spectral radius above one at resonance. '
         'Their excess radii at the shorter step are indistinguishable from '
         'zero on this scale.')


def refine(samples, axis, factor):
    """Sample the odd-grid Fourier interpolant without changing its band."""
    n = samples.shape[axis]
    assert n % 2
    modes = np.fft.rfft(samples, norm='forward', axis=axis)
    return np.fft.irfft(modes, n=n*factor, norm='forward', axis=axis)


LEVELS = (-.10, -.06, -.04, .04, .06, .10)


def sea_map(ax, field, *, extremes=False):
    field = refine(refine(field, 1, 10), 0, 20)
    assert abs(field).max() <= .1
    if extremes:
        cmap = plt.get_cmap(hs.SIGNED_COLORMAP, len(LEVELS)-1)
        colors = dict(cmap=cmap, norm=BoundaryNorm(LEVELS, cmap.N))
    else:
        colors = dict(cmap=hs.SIGNED_COLORMAP, vmin=-.1, vmax=.1)
    # Centre each cell on its grid node and wrap the two periodic seams.
    ny, nx = field.shape
    dx, dy = .5/nx, .5/ny
    image = ax.imshow(np.pad(field, ((0, 1), (0, 1)), mode='wrap'),
                      extent=(-dx, 1+dx, -dy, 1+dy), origin='lower',
                      aspect=.5, interpolation='nearest', **colors)
    ax.set(xlim=(0, 1), ylim=(0, 1), xticks=TICKS, yticks=(0, .5, 1))
    return image


def scale(fig, image, axes, *, extremes=False):
    return hs.colorbar(fig, image, axes, r'Elevation $\eta$',
                       ticks=LEVELS if extremes else (-.1, -.05, 0, .05, .1),
                       pad=.035, shrink=.82 if extremes else .55, aspect=19)


def seas():
    a = read('sea')
    fields = a.eta.reshape(-1, 17, 65)
    line = read('long').eta.reshape(17, 65)
    assert max(abs(fields).max(), abs(line).max()) <= .1
    fig, axes = pair(2.1)
    for ax, field, title in zip(axes, (line, fields[0]),
                                ('(a) Long crests', '(b) Directional spreading')):
        hs.panel(ax, title)
        image = sea_map(ax, field)
        ax.set(xlabel=r'$x/L_x$', ylabel=r'$y/L_y$')
    scale(fig, image, axes)
    save(fig, 'sea-spreading', 'Changing direction at fixed variance',
         'The two initial surfaces share a height scale. Continuous stripes '
         'in the long-crested sea give way to short, oblique crests.')

    b = read('section')
    z = b.eta.reshape(-1, 65)
    assert np.array_equal(z[::4], fields[:, 0, :])
    z = refine(z, 1, 6)
    assert abs(z).max() <= .1
    fig, ax = plt.subplots(figsize=(hs.WIDTH, 3.16))
    dx, dt = .5/z.shape[1], 2/(len(z)-1)
    image = ax.imshow(np.column_stack((z, z[:, 0])), origin='lower', aspect='auto',
                      extent=(-dx, 1+dx, -dt, 4+dt), interpolation='nearest',
                      cmap=hs.SIGNED_COLORMAP, vmin=-.1, vmax=.1)
    ax.set(xlim=(0, 1), ylim=(0, 4), xticks=TICKS, yticks=range(5),
           xlabel=r'Position $x/L_x$ at $y=0$', ylabel=r'Time $t/P$')
    # Mark the checkpoint outside the record so no crest is obscured.
    ax.plot([1.02], [b.restart[0]], marker='<', ms=6, mfc='white', mec=hs.OCHRE,
            mew=1.5, clip_on=False, ls='none')
    hs.colorbar(fig, image, ax, r'Elevation $\eta$', pad=.06, shrink=1,
                ticks=(-.1, -.05, 0, .05, .1))
    save(fig, 'sea-restart', 'A section through the resumed sea',
         'A triangle marks the accepted step at the interruption. Rising '
         'diagonal bands trace crests moving to the right before and after it.')


def section(ax, key, frame):
    """Use the same data and geometry for the moving and printed snapshots."""
    if key == SEA:
        return sea_map(ax, frame.eta.reshape(17, 65), extremes=True)
    ylim = {TRAIN: .145, ORDER: .125, PAIR: 1.2}[key]
    ax.set(xlim=(0, 1), xticks=TICKS, ylim=(-ylim, ylim),
           yticks=(-1, 0, 1) if key == PAIR else (-.1, 0, .1))
    level(ax)
    if key == PAIR:
        wave(ax, frame.carrier, label='Carrier')
        wave(ax, frame.fast, 1, label='Fast disturbance')
    else:
        wave(ax, frame.eta, water=True, label=r'Surface $\eta$')
        if key == TRAIN:
            # Every second interior grid point. The vertical offset is 0.6 w
            # in the nondimensional units of the travelling-wave experiment.
            sites = frame[10::20]
            ax.quiver(sites.x, sites.eta, np.zeros(len(sites)), .6*sites.w,
                      color=hs.WINE, angles='xy', scale_units='xy', scale=1,
                      width=.0045, headwidth=3.6, headlength=4, minlength=0,
                      zorder=3)
        else:
            wave(ax, 1e3*frame.residual, 1, label=r'Error $\times\,10^3$')


def labels(key):
    if key == SEA:
        return r'$x/L_x$', r'$y/L_y$'
    return SPACE, 'Normalised elevation' if key == PAIR else 'Elevation'


def stamp(key, frame):
    unit = {TRAIN: 'T', ORDER: 'T', PAIR: r'h_{\rm res}', SEA: 'P'}[key]
    return rf'$t/{unit}={frame.t[0]:.2f}$'


def key_above(fig, ax, key, *, moving=False):
    """Leave the top right clear for the reader's motion control on phones."""
    titles = {TRAIN: 'One circuit of a Stokes wave',
              ORDER: 'A travelling train at order three',
              PAIR: 'One resonant step',
              SEA: 'A directional sea over four periods'}
    handles, _ = ax.get_legend_handles_labels()
    if key == TRAIN:
        handles.append(Line2D([], [], ls='none', marker=r'$\uparrow$', ms=12,
                              color=hs.WINE, label='Vertical velocity'))
    if key == SEA:
        handles = [Patch(facecolor=color, label=name)
                   for color, name in ((hs.NAVY, 'Crests'), (hs.WINE, 'Troughs'))]
    position = (dict(loc='upper left', bbox_to_anchor=(.045, 1))
                if moving else dict(loc='outside upper left'))
    fig.legend(handles=handles, title=titles[key], title_fontsize=11,
               alignment='left', ncol=2, borderpad=.85, **position)


def montage(key, frames, indices, title, description):
    height = 3.85 if key == SEA else 4.24
    fig, axes = plt.subplots(2, 2, sharex=True, sharey=True,
                             figsize=(hs.WIDTH, height), layout='constrained')
    xlabel, ylabel = labels(key)
    for ax, index in zip(axes.flat, indices):
        frame = frames[index]
        image = section(ax, key, frame)
        hs.panel(ax, stamp(key, frame))
        if ax.get_subplotspec().is_first_col():
            ax.set_ylabel(ylabel)
        if ax.get_subplotspec().is_last_row():
            ax.set_xlabel(xlabel)
    key_above(fig, axes[0, 0], key)
    if key == SEA:
        scale(fig, image, axes, extremes=True)
    save(fig, key, title, description)


def animation(key, data, indices, title, description, *, periodic=False):
    rows = read(data)
    frames = rows.reshape(-1, 65*17 if key == SEA else 330)
    if periodic:
        frames = frames[:-1]
    montage(key, frames, indices, title, description)

    fig, ax = plt.subplots(figsize=(hs.WIDTH, 3.4 if key == SEA else 3.1),
                           dpi=150, layout='none')
    fig.patch.set_facecolor(hs.PAPER)
    fig.subplots_adjust(left=.125, right=.765 if key == SEA else .963,
                        top=.76, bottom=.19)
    xlabel, ylabel = labels(key)
    images = []
    for i, frame in enumerate(frames):
        ax.clear()
        ax.set_facecolor(hs.PAPER)
        image = section(ax, key, frame)
        ax.set(xlabel=xlabel, ylabel=ylabel)
        if i == 0:
            key_above(fig, ax, key, moving=True)
        if key == SEA and i == 0:
            cax = fig.add_axes([.81, .19, .016, .57], facecolor=hs.PAPER)
            bar = fig.colorbar(image, cax=cax, label=r'Elevation $\eta$',
                               ticks=LEVELS)
            bar.outline.set_linewidth(.5)
        ax.text(.60, .89, stamp(key, frame), transform=fig.transFigure,
                va='center', ha='right', bbox=dict(boxstyle='round,pad=.3',
                fc=hs.PAPER, ec=hs.MIST, lw=.75))
        check_layout(fig, f'{key} frame {i}')
        images.append(fig_to_rgb(fig))
    plt.close(fig)
    path = docs / 'figures' / f'{key}.gif'
    save_gif(images, path, fps=16, end_hold_ms=0 if periodic else 500,
             max_colors=112 if key == SEA else 64, dither=key == SEA)
    print(key, len(images), 'frames,', path.stat().st_size, 'bytes')


def movies():
    animation(TRAIN, 'train', (0, 12, 24, 36), 'One circuit of the travelling train',
              'The crest moves to the right. Arrows show upward fluid velocity '
              'ahead of the crest and downward velocity behind it.', periodic=True)
    animation(ORDER, 'order', (12, 24, 36, 48), 'The error travels with the wave',
              'The order-three wave and its signed difference from a rigid '
              'translation are shown at quarter turns. The difference is magnified '
              'one thousand times.')
    animation(PAIR, 'encounter', (0, 16, 32, 48), 'A second encounter after one step',
              'The carrier travels right while an independent second-harmonic '
              'disturbance travels left. Their crests meet again at the resonant step.')
    animation(SEA, 'sea', (0, 12, 24, 48), 'Four periods of the directional sea',
              'Blue crests and red troughs exceed 0.04 in magnitude. Darker '
              'patches exceed 0.06. Times are in peak periods.')


if __name__ == '__main__':
    stokes()
    order()
    integrators()
    seas()
    movies()
