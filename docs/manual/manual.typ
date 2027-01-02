// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#set cite(form: "prose")
#show: manual.with(
  subtitle: "Gravity waves on a periodic free surface",
  opening: [
    How accurately can we follow a crest for one wavelength? A small energy drift alone cannot answer that question. Start with a wave whose speed is known independently. Then vary the amplitude order, the Fourier band, the time step and the working precision.

    #drawing("surface-geometry",caption:[The periodic surface over horizontal coordinate $x$ defines the top of each water column. Still-water depth $d$ runs from the flat bed to $z=0$, total depth is $H=d+η$, and wave height $H_w$ runs from trough to crest.],placement:none) <fig-surface-geometry>

    The unknowns are the elevation of the surface and the potential there. The harmonic extension determines the boundary flux. The chapters that follow show which properties of that extension survive when the series and the grid are finite, and extend the framework to uneven beds with capillarity and visco-potential damping (@variable-bed-hos), moving mixed Eulerian–Lagrangian surface markers (@mel-hos), and exact discrete adjoints, checkpointing, and offshore boundary coupling (@adjoint-coupling).
  ],
  verso: [
    #text(size:17pt,weight:"bold")[A wave as its own reference]

    A deep-water train of steepness $0.1$ travels one wavelength on 33 nodes. The difference below is the norm of the change in elevation divided by the initial norm. Only the order of the surface equations changes. The norm includes both translation and deformation. The next experiment separates them. The speed comes from a separate conformal calculation following @Clamond2018b.

    #numbers-table("period-errors",compact:true)
    #drawing("one-period",caption:[The upper panel compares the initial profile with its order-three return. The lower panel compares signed elevation changes at orders three, five and seven after one circuit.],placement:none) <fig-one-period>

    Use the signed carrier angle and the actual crest in @first-wave to interpret this discrepancy. The experiment in @order-test also shows how an increase in order can eventually cost correct digits.
  ],
  guide: [
    Start with @first-wave and @train-test for a one-hour reading path. Then compare the two phase measurements in @phase and the refinement procedure in @validation. Use @choose to select the equations and @padding to size the products. Read @step-resonance and @phase together before trusting a small return error. The four flat-bed experiments in @experiments print their own checks. Jump straight to @variable-bed-hos for uneven beds, capillarity, and visco-potential damping, to @mel-hos for moving surface markers and Stokes drift, or to @adjoint-coupling for discrete adjoints, binomial checkpointing, and offshore boundary handoffs. The notation and the calls at the end give units and conventions.
  ],
)
#include "first-wave.typ"
#include "models.typ"
#include "surface.typ"
#include "grids.typ"
#include "products.typ"
#include "transforms.typ"
#include "trains.typ"
#include "seas.typ"
#include "stepping.typ"
#include "resonance.typ"
#include "reversal.typ"
#include "short-waves.typ"
#include "precision.typ"
#include "records.typ"
#include "verification.typ"
#include "tutorials.typ"
#include "variable_bed.typ"
#include "mel_hos.typ"
#include "adjoint_coupling.typ"
#include "notation.typ"

= Calls and sources <names>
#reference()
#heading(level:2,numbering:none,outlined:false)[Sources]
#bibliography("/refs.bib",style:"/WaterWaveDocs/references.csl",title:none)
