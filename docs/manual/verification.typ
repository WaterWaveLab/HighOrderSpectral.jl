// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

= What establishes accuracy? <validation>

Choose the observable before refining a run. An elevation at one point, an unwrapped phase and an integrated invariant respond differently to error. The distinction between numerical verification and physical validation follows @Roache1997, @Roache2002, @Roy2005a and @Oberkampf2010. Agreement with a mathematical reference tests the computation. A claim about actual sea conditions also needs independent observations and uncertainties.

== Begin with quantities known exactly

For a single signed harmonic compare the flat multiplier, phase sign and linear propagation with @choose. A constant height should create only the uniform gravity shear in a spatially constant state. Compare both signed excess volume $∫ η$ and the total volume $d product_r L_r+∫ η$ at finite depth. Deep water has infinite total volume. Use excess volume to measure drift there. The energy and momentum returned by the library include density. Divide both by density when testing @canonical and @momentum. The velocity-only kinetic diagnostic uses the consistent flux of the same degree and need not stay constant along that evolution.

On a small odd grid write out the signed modes. Multiply by looping over sums of integer indices with no modular reduction, apply each multiplier to the full intermediate dictionary, then select the target band. This independent computation tests @triangle and @padding. On an even grid split and combine as in @nyquist. Include a mode that goes outside and returns, an oblique pair on a rectangle and a nonzero mean. The wrong three-node energy in @power and the endpoint rate in @endpoint are adverse controls. A test suite that declares both effects impossible cannot distinguish equations from sampling.

== Separate four limits

At fixed order and band decrease the step, using the same physical endpoint. For differences $d_h=‖u_h-u_(h/2)‖$ the ratio $log_2 (d_h/d_(h/2))$ approaches $p$ if $u_h=u+C h^p+o(h^p)$ with nonzero $C$. This follows by factoring $h^p (1-2^(-p))$ from the difference. Check another halving and the individual phases. Adaptive tolerance measures a local estimate and supplies no prescribed global order in the tolerance.

Then enlarge the band at tight temporal resolution. Compare the shared lower modes and separately measure the tail. Refine the amplitude order at the same physical initial state. If the error turns upwards, repeat at higher precision with independently regenerated input. The reference train tests the steady Euler equations as well as the evolution approximation. A tighter run at fixed cutoff tests only time integration. Preserve the box lengths when refining a train. For a localized pulse also vary the period to separate the image tail in @transit.

== Symmetries, derivatives and records

At a differentiable state compute the exact finite-dimensional action of @nyquist and compare with $(F(u+h v)-F(u-h v))/(2h)$. Expanding the two polynomials cancels even powers, giving a quadratic discrepancy until subtraction loses precision. Vary $h$ to identify both regions. The derivative of translation covariance gives $F'(u) X u=X F(u)$ on every supported continuous axis. Test sign reversal with the extra minus sign of @return. Track upper-band and endpoint shares and report both the outward phase and return error.

A WaterWaveTestSuite contract comparison should query `WaterWaveBase.capabilities`, use `domain` and `surface_nodes` to check coordinate order, test both allocating and mutating forms, and restrict invariant tests to `conserved_quantities`. In particular a line returns scalar momentum, a rectangle two components. A conservative model on mixed odd and even axes may expose fewer invariants than an individual odd-axis proof permits. A contract check cannot certify spatial convergence.

Record type, precision, density, depth, gravity, order, truncation, band, tolerances, time method, rejected trials, transform counts, initial spectrum and output times. Verify native restart by comparing both complex arrays bitwise. Verify SI export independently of restart with the grid shape, scaled clock, potential dimensions and a known linear mode. The core `HOSProblem` intentionally excludes built-in spectral filtering, wave-breaking dissipation, and wind forcing, keeping the flat-bed free-surface model explicit and unforced; uneven bathymetry, capillarity, and visco-potential damping live in `VariableBedHOSProblem` (@variable-bed-hos), moving surface markers live in `MELHOSProblem` (@mel-hos), and incident interior-section extraction for offshore coupling lives in `extract_offshore_boundary` (@adjoint-coupling). The four flat-bed experiments that follow combine these checks without assuming a universal error threshold.
