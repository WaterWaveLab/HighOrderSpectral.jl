# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
"""Regenerate the variable-bed figures from the five-part HOS experiment.

Use a scratch folder outside the checkout. Run from the repository root
with the local tutorial dependencies on JULIA_LOAD_PATH.

    python3 -B docs/plots/blender_variable_bed_hos.py sample /tmp/hos
    nice -n 15 blender --background --threads 4 --python-exit-code 1 \
        --python docs/plots/blender_variable_bed_hos.py -- render /tmp/hos
    python3 -B docs/plots/blender_variable_bed_hos.py compose /tmp/hos

The render uses the same oblique train as the last experiment on a refined
grid. The movie and energy records share the 513-node packet calculation.
"""
import math
import os
from pathlib import Path
import subprocess
import sys

import numpy as np

DOCS = Path(__file__).resolve().parents[1]
STEM = "hos_variable_bed_"
FRAMES = 41
NX, NY = 129, 97

# Read the tutorial itself so the printed checks run before exporting data.
# Fields in the binary files use Julia's first-index-fastest ordering.
JULIA = r"""
include(ARGS[1])
const root = ARGS[2]
nx,ny = parse.(Int,ARGS[3:4])
vb_fine = vb_mound(nx,ny,0.0)
@assert abs(vb_fine.ratio-1) < 3e-8
@assert abs(vb_fine.focus/vb_clear.focus-1) < 0.05
println("Refined lee to flank ratio ",vb_fine.focus)
open(joinpath(root,"mound.f64"),"w") do io
    write(io,vb_fine.z,vb_fine.depth)
end
open(joinpath(root,"bragg.txt"),"w") do io
    for m in 1:4
        println(io,join((m,vb_err[m],vb_bragg(m),vb_R)," "))
    end
end
function record(root)
    p,u = vb_packet(513,3,0.46,0.0)
    q,v = vb_packet(513,3,0.46,vb_ν)
    s = vb_W.TimeStepper(p,u;method=vb_W.LawsonRK4())
    r = vb_W.TimeStepper(q,v;method=vb_W.LawsonRK4())
    E = vb_B.energy(p,u)
    open(joinpath(root,"group.f64"),"w") do io
        write(io,bathymetry(p))
        open(joinpath(root,"decay.txt"),"w") do history
            for j in 0:280
                if j > 0
                    step!(u,p,0.4,s)
                    step!(v,q,0.4,r)
                end
                iszero(j % 7) || continue
                t = j*0.4
                write(io,surface_elevation(p,u),surface_elevation(q,v))
                row = (t,vb_B.energy(p,u)/E,vb_B.energy(q,v)/E,
                       exp(-2vb_γs*t),exp(-2vb_γ*t))
                println(history,join(row," "))
            end
        end
    end
    @assert vb_B.energy(p,u)/E ≈ vb_bar.ratio
    @assert vb_B.energy(q,v)/E ≈ vb_loss.ratio
end
record(root)
"""


def sample(root):
    env = dict(os.environ, JULIA_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
    script = DOCS / "examples" / "tut_variable_bed_hos.jl"
    subprocess.run(["nice", "-n", "15", env.get("JULIA", "julia"),
                    "--startup-file=no", "--threads=1", f"--project={DOCS.parent}",
                    "-e", JULIA, str(script), str(root), str(NX), str(NY)],
                   env=env, check=True)


def interpolate(z, factor):
    """Evaluate an odd Fourier grid on a denser mesh with periodic endpoints."""
    ny, nx = z.shape
    assert nx % 2 and ny % 2 and factor % 2
    modes = np.fft.fftshift(np.fft.fft2(z))
    padded = np.pad(modes, ((factor//2 * ny,) * 2, (factor//2 * nx,) * 2))
    fine = np.fft.ifft2(np.fft.ifftshift(padded)).real * factor**2
    np.testing.assert_allclose(fine[::factor, ::factor], z, atol=1e-12)
    return np.pad(fine, ((0, 1), (0, 1)), mode="wrap")



# Unlit colour ramp in sRGB. Cycles adds directional light and reflections.
OCEAN = ("#23373B", "#064C72", "#0072B2", "#0CABBC", "#A1F3EF")
BED = "#C87A3B"
SURFACE_SCALE = 38
DEPTH_SCALE = 5.6


def linear(hex_colour):
    rgb = bytes.fromhex(hex_colour.lstrip("#"))
    return tuple(((c/255 + .055) / 1.055)**2.4 if c > 10 else c/3294.6
                 for c in rgb) + (1,)


def material(name, stops, roughness, *, water=False, grain=False):
    import bpy
    mat = bpy.data.materials.new(name)
    nodes, links = mat.node_tree.nodes, mat.node_tree.links
    shader = nodes.get("Principled BSDF")
    shader.inputs["Roughness"].default_value = roughness
    if water:
        shader.inputs["IOR"].default_value = 1.333
        shader.inputs["Transmission Weight"].default_value = .34
        shader.inputs["Coat Weight"].default_value = .48
        shader.inputs["Coat Roughness"].default_value = .07
        shader.inputs["Alpha"].default_value = .82 if name == "Free surface" else .68
    xyz = nodes.new("ShaderNodeSeparateXYZ")
    geom = nodes.new("ShaderNodeNewGeometry")
    links.new(geom.outputs["Position"], xyz.inputs[0])
    coord = nodes.new("ShaderNodeMapRange")
    lo, hi = stops[0][0], stops[-1][0]
    coord.inputs["From Min"].default_value = lo
    coord.inputs["From Max"].default_value = hi
    links.new(xyz.outputs["Z"], coord.inputs["Value"])
    ramp = nodes.new("ShaderNodeValToRGB")
    colours = ramp.color_ramp.elements
    colours.remove(colours[1])
    for i, (height, colour) in enumerate(stops):
        stop = colours.new((height-lo)/(hi-lo)) if i else colours[0]
        stop.color = linear(colour)
    links.new(coord.outputs["Result"], ramp.inputs[0])
    links.new(ramp.outputs["Color"], shader.inputs["Base Color"])
    if grain:
        tex = nodes.new("ShaderNodeTexNoise")
        tex.inputs["Scale"].default_value = 6
        tex.inputs["Detail"].default_value = 4.5
        tex.inputs["Roughness"].default_value = .7
        links.new(geom.outputs["Position"], tex.inputs["Vector"])
        bump = nodes.new("ShaderNodeBump")
        bump.inputs["Strength"].default_value = .62
        bump.inputs["Distance"].default_value = .079
        links.new(tex.outputs["Fac"], bump.inputs["Height"])
        links.new(bump.outputs["Normal"], shader.inputs["Normal"])
    return mat


def slab(name, top, bottom, width, surface, section):
    """Close all faces of a water or sediment volume at the same cut."""
    import bpy
    ny, nx = top.shape
    x, y = np.meshgrid(np.linspace(-24, 24, nx), np.linspace(-width/2, width/2, ny))
    vertices = np.column_stack((x.ravel(), y.ravel(), top.ravel()))
    n = nx*ny
    ids = np.arange(n).reshape(top.shape)
    rim = np.r_[ids[0, :-1], ids[:-1, -1], ids[-1, :0:-1], ids[:0:-1, 0]]
    faces = ids[:-1, :-1].ravel()[:, None] + np.array([0, 1, nx+1, nx])
    side = np.column_stack((rim, n+rim, n+np.roll(rim, -1), np.roll(rim, -1)))
    mesh = bpy.data.meshes.new(name)
    foot = vertices.copy()
    foot[:, 2] = bottom.ravel()
    mesh.from_pydata(np.vstack([vertices, foot]).tolist(), [],
                     np.vstack([faces, n+faces[:, ::-1], side]).tolist())
    mesh.materials.append(surface)
    mesh.materials.append(section)
    mesh.polygons.foreach_set("use_smooth", np.arange(len(mesh.polygons)) < 2*len(faces))
    mesh.polygons.foreach_set("material_index", np.asarray(
        np.arange(len(mesh.polygons)) >= 2*len(faces), dtype=np.int32))
    obj = bpy.data.objects.new(name, mesh)
    bpy.context.scene.collection.objects.link(obj)
    return obj


def render(root, trial):
    import bpy
    from mathutils import Vector

    bpy.ops.wm.read_factory_settings(use_empty=True)
    scene = bpy.context.scene
    scene.render.engine = "CYCLES"
    scene.render.threads_mode = "FIXED"
    scene.render.threads = 4
    scene.cycles.device = "CPU"
    scene.cycles.samples = 10 if trial else 64
    scene.cycles.seed = 12
    scene.cycles.use_denoising = True
    scene.cycles.max_bounces = 6
    scene.view_settings.view_transform = "Standard"
    scene.render.resolution_x = 880 if trial else 1680
    scene.render.resolution_y = round(scene.render.resolution_x*.532)
    scene.render.resolution_percentage = 100
    scene.render.image_settings.file_format = "PNG"
    scene.render.image_settings.color_mode = "RGB"

    # Soft sky and a narrow luminous strip reflected by the crest faces.
    world = bpy.data.worlds.new("Studio")
    scene.world = world
    nodes, links = world.node_tree.nodes, world.node_tree.links
    sky = nodes.get("Background")
    sky.inputs["Color"].default_value = (.85, .92, 1, 1)
    sky.inputs["Strength"].default_value = .63
    glow = nodes.new("ShaderNodeBackground")
    glow.inputs["Color"].default_value = (.82, .97, 1, 1)
    glow.inputs["Strength"].default_value = 7.8
    dot = nodes.new("ShaderNodeVectorMath")
    dot.operation = "DOT_PRODUCT"
    dot.inputs[1].default_value = (-.145, .76, .634)
    links.new(nodes.new("ShaderNodeTexCoord").outputs["Generated"], dot.inputs[0])
    mask = nodes.new("ShaderNodeMapRange")
    links.new(dot.outputs["Value"], mask.inputs[0])
    mask.inputs["From Min"].default_value = .975
    mask.inputs["From Max"].default_value = .998
    gate = nodes.new("ShaderNodeMath")
    gate.operation = "MULTIPLY"
    links.new(nodes.new("ShaderNodeLightPath").outputs["Is Glossy Ray"], gate.inputs[0])
    links.new(mask.outputs[0], gate.inputs[1])
    mix = nodes.new("ShaderNodeMixShader")
    links.new(gate.outputs[0], mix.inputs[0])
    links.new(sky.outputs[0], mix.inputs[1])
    links.new(glow.outputs[0], mix.inputs[2])
    links.new(mix.outputs[0], nodes.get("World Output").inputs["Surface"])
    bpy.ops.object.light_add(type="SUN", rotation=tuple(map(math.radians, (44, -20, -32))))
    sun = bpy.context.object
    sun.data.energy = 2.16
    sun.data.angle = .12
    for point, energy in (((-10, 15, 14), 950), ((14, -24, 19), 1150)):
        bpy.ops.object.light_add(type="AREA", location=point)
        lamp = bpy.context.object
        lamp.visible_glossy = False
        lamp.data.energy = energy
        lamp.data.shape = "RECTANGLE"
        lamp.data.size, lamp.data.size_y = 27, 4
        lamp.rotation_euler = (-lamp.location).to_track_quat("-Z", "Y").to_euler()

    floor = -6.58
    bpy.ops.mesh.primitive_plane_add(size=200, location=(0, 0, floor))
    paper = material("Warm paper", [(-7, "#FFF7E7"), (-4, "#FFF7E7")], .95)
    bpy.context.object.data.materials.append(paper)
    sand = material("Sand", [(-5.6, "#245967"), (-5.3, "#8E713D"),
                              (-4.65, BED), (-3.05, "#FFE3A4")], .84, grain=True)
    cut = material("Mound section", [(floor, "#843F21"), (-5.65, BED),
                                    (-3., "#FFD182")], .81, grain=True)
    ocean = material("Free surface", list(zip(np.linspace(-.03, .03, 5)*SURFACE_SCALE,
                                              OCEAN)), .129, water=True)
    face = material("Glass", [(-5.6, "#095564"), (-.7, "#0E9CAE"),
                               (1.25, "#8BE0DF")], .14, water=True)
    fields = np.fromfile(root / "mound.f64").reshape(2, NY, NX)
    eta, depth = (interpolate(z, 5) for z in fields)
    first = round(16/36*(len(depth)-1))
    width = 36*(1-first/(len(depth)-1))
    surface = SURFACE_SCALE*eta[first:]
    bed = -DEPTH_SCALE*depth[first:]
    assert np.all(surface > bed)
    slab("Mound", bed, np.full_like(bed, floor), width, sand, cut)
    volume = slab("Water", surface, bed + .003, width, ocean, face)
    volume.visible_shadow = True
    target = Vector((0, 0, -2.5))
    eye = Vector((-16, -45, 34))
    bpy.ops.object.camera_add(location=target+eye)
    camera = bpy.context.object
    camera.rotation_euler = (-eye).to_track_quat("-Z", "Y").to_euler()
    camera.data.type = "ORTHO"
    camera.data.ortho_scale = 56.1
    scene.camera = camera
    scene.render.filepath = str(root / ("trial.png" if trial else "preview_blender.png"))
    bpy.ops.render.render(write_still=True)



def hero(root, hs, plt, save):
    from matplotlib.colors import LinearSegmentedColormap, Normalize
    from matplotlib.cm import ScalarMappable
    from PIL import Image

    fig = plt.figure(figsize=(hs.WIDTH, 4.03))
    view = fig.add_axes([0, .2, 1, .8])
    view.set_axis_off()
    with Image.open(root / "preview_blender.png") as ocean:
        ocean.thumbnail((1040, 560), Image.Resampling.LANCZOS)
        view.imshow(ocean, interpolation="none")
    cmap = LinearSegmentedColormap.from_list("Surface", OCEAN)
    ramp = ScalarMappable(Normalize(-3, 3), cmap)
    key = fig.add_axes([.525, .106, .445, .028])
    bar = fig.colorbar(ramp, cax=key, ticks=[-3, -1.5, 0, 1.5, 3],
                       orientation="horizontal")
    bar.outline.set_visible(False)
    bar.ax.tick_params(labelsize=9, length=2, pad=3)
    key.set_title(r"Elevation $\eta$ (cm) before lighting", fontsize=10, pad=5)
    fig.text(.021, .139, r"Oblique incidence   $\cdot$   $t=20$ s", color=hs.NAVY,
             weight="bold", size=11)
    fig.text(.021, .083, r"Front section   $0 \leqslant x \leqslant 48$ m", size=9.5)
    fig.text(.021, .028, r"Depth $\times\,5.6$    Elevation $\times\,38$", size=9.5)
    save(fig, STEM + "blender", "Refraction across a submerged mound",
         "An oblique train crosses a mound near x = 16 m. The bent central crest "
         "rises behind the mound at 20 s. Depth is magnified 5.6 times and "
         "surface elevation 38 times. Colours encode elevation before lighting.")


    # Let browsers interpolate the raster also at non-integer display sizes.
    svg = DOCS / "figures" / (STEM+"blender.svg")
    svg.write_text(svg.read_text().replace(' image-rendering="pixelated"', ''))


def comparison(root, hs, plt, save):
    m, potential, reflected, theory = np.loadtxt(root/"bragg.txt").T
    t, free, damped, local, total = np.loadtxt(root/"decay.txt").T
    fig, (a, b) = plt.subplots(1, 2, figsize=(hs.WIDTH, 3.55))
    fig.subplots_adjust(left=.117, right=.972, top=.866, bottom=.35, wspace=.44)
    for i, (error, label) in enumerate([
            (potential, "Bed potential"), (abs(reflected/theory-1), "Bragg ratio")]):
        a.plot(m, error, **hs.series(i), ms=4.4, label=label)
    hs.panel(a, "(a) Bottom expansion", pad=8)
    a.set(yscale="log", xlabel=r"Bottom order $M_b$", ylabel="Normalised error",
          xticks=m, xlim=(.82, 4.18), ylim=(4e-8, 1.1e-2), yticks=10.**np.arange(-7, -1))
    hs.grid(a)
    a.legend(loc="upper center", bbox_to_anchor=(.5, -.280), fontsize=9)
    hs.panel(b, "(b) Wave energy", pad=8)
    b.set(xlabel=r"Time $t$ (s)", ylabel=r"Energy fraction $E(t)/E(0)$",
          xlim=(-3, 115), xticks=[0, 28, 56, 84, 112],
          ylim=(.36, 1.043), yticks=[.4, .6, .8, 1.])
    b.plot(t, free, color=hs.NAVY, lw=1.5, label="Inviscid")
    b.plot(t, damped, color=hs.WINE, lw=1.55, label="Damped")
    b.plot(t, local, color=hs.TEAL, marker="s", mfc="white", ms=3.0, markevery=5,
           lw=.95, ls="--", label="Surface")
    b.plot(t, total, color=hs.OCHRE, marker="o", mfc="white", ms=3.2, markevery=4,
           lw=1.05, ls=":", label="Both")
    b.legend(loc="upper center", bbox_to_anchor=(.48, -.280), ncol=2, fontsize=8.6,
             handlelength=1.8, columnspacing=.96, handletextpad=.45)
    save(fig, STEM + "conv", "Bottom-order convergence and attenuation",
         "The bed trace error falls by three decades while the relative difference "
         "from the leading Bragg formula levels near 10⁻⁷. The damped packet retains "
         "40.5 percent of its energy. A single carrier with both losses retains 42.3 percent.")


def section(fig, box, time, depth, waves, hs, labels=True, movie=False):
    """Separate scales keep the bar and both measured profiles legible."""
    x = np.arange(len(depth))*128*np.pi/len(depth)
    x0, y0, width, height = box
    surface = fig.add_axes([x0, y0+height*.29, width, height*.71])
    bed = fig.add_axes([x0, y0, width, height*.205])
    for a in (surface, bed):
        a.set_xlim(46, 264)
        a.set_xticks([60, 120, 180, 240] if not movie else [60, 100, 140, 180, 220, 260])
        a.tick_params(labelsize=9, length=2.5, pad=3)
        a.tick_params(axis="y", labelleft=labels)
    surface.set_ylim(-1.55, 1.55)
    surface.set_yticks([-1, 0, 1])
    surface.tick_params(axis="x", bottom=False, labelbottom=False)
    surface.spines["bottom"].set_visible(False)
    surface.axhline(0, color=hs.MIST, lw=.7)
    width = 1.65 if movie else 1.22
    for i, colour in enumerate((hs.NAVY, hs.WINE)):
        surface.plot(x, 100*waves[i], color=colour, lw=width,
                     ls="-" if i == 0 else (0, (3.5, 1.8)),
                     label=("Inviscid", "Damped")[i])
    bed.set_ylim(-1.12, -.45)
    bed.set_yticks([-1, -.5], ["−1", "−0.5"])
    bed.fill_between(x, -1.12, -depth, color=hs.SAND)
    bed.plot(x, -depth, color=hs.OCHRE, lw=1.3, label="Bed")
    if labels:
        surface.set_ylabel(r"$\eta$ (cm)", size=10)
        bed.set_ylabel(r"$z$ (m)", size=10)
    surface.set_title(rf"$t={time:g}$ s", pad=6, fontsize=11, color=hs.NAVY)
    return surface, bed


def motion(root, hs, plt, save, check_layout):
    from anim_helper import fig_to_rgb, save_gif
    data = np.fromfile(root / "group.f64").reshape(1 + 2*FRAMES, 513)
    depth, waves = data[0], data[1:].reshape(FRAMES, 2, 513)
    t, free, damped = np.loadtxt(root / "decay.txt").T[:3]
    assert len(t) == FRAMES and np.all(abs(free-1) < 4e-7)
    fig = plt.figure(figsize=(hs.WIDTH, 3.01))
    for i, j in enumerate((0, 20, 40)):
        box = (.12+.298*i, .190, .266, .598)
        a, b = section(fig, box, t[j], depth, waves[j], hs, labels=(i == 0))
    fig.legend(handles=[*a.lines[1:], b.lines[0]], loc="upper center", ncol=3,
               fontsize=10, bbox_to_anchor=(.53, 1.015))
    fig.text(.548, .019, r"Position $x$ (m)", ha="center", size=10.5)
    save(fig, STEM + "motion", "A wave packet climbs a submerged bar",
         "Profiles at 0, 56 and 112 seconds show lower crests with damping. "
         "Lower axes show the fixed bed.")
    frames = []
    for j, time in enumerate(t):
        fig = plt.figure(figsize=(6.55, 3.45), dpi=115, facecolor=hs.PAPER)
        a, b = section(fig, (.107, .164, .86, .607), time, depth, waves[j], hs, movie=True)
        for ax in (a,b):
            ax.set_facecolor(hs.PAPER)
        a.set_title("")
        a.set_title(f"Time  {time:.1f} s", loc="left", fontsize=11, pad=9, color=hs.NAVY)
        a.set_title(f"Damped energy  {100*damped[j]:.1f}%", loc="right",
                    fontsize=11, pad=9, color=hs.WINE)
        b.set_xlabel(r"Position $x$ (m)", fontsize=10, labelpad=3)
        fig.legend(handles=[*a.lines[1:],b.lines[0]], loc="upper center", ncol=3,
                   bbox_to_anchor=(.53, 1.01), fontsize=10.5)
        check_layout(fig, f"frame {j}")
        frames.append(fig_to_rgb(fig))
        plt.close(fig)
    save_gif(frames, DOCS / "figures" / (STEM+"motion.gif"), fps=9, end_hold_ms=950)


def compose(root):
    from style import hs, plt, save, check_layout
    plt.rcParams["figure.constrained_layout.use"] = False
    hero(root, hs, plt, save)
    comparison(root, hs, plt, save)
    motion(root, hs, plt, save, check_layout)


def main():
    args = sys.argv[sys.argv.index("--")+1:] if "--" in sys.argv else sys.argv[1:]
    action, folder = args
    root = Path(folder).expanduser().resolve()
    if root.is_relative_to(DOCS.parent):
        raise ValueError("Choose a scratch folder outside the repository.")
    root.mkdir(parents=True, exist_ok=True)
    if action == "sample":
        sample(root)
    elif action in ("render", "trial"):
        render(root, action == "trial")
    elif action == "compose":
        compose(root)
    else:
        raise ValueError("Choose sample, render or compose.")


if __name__ == "__main__":
    main()
