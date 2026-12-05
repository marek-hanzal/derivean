# Credits: elementary functions

Part of [Credits](../credits.md); the entry format is explained there. The correctly rounded library itself, CORE-MATH, is under [libraries](libraries.md).

### Trefethen 2019: Chebyshev interpolation
Trefethen, L. N. (2019). *Approximation Theory and Approximation Practice*, extended edition. SIAM, Philadelphia. ISBN 978-1-611975-93-2. (First edition 2013.)
- **Model:** a smooth function interpolated at the Chebyshev points of its interval comes within a small factor of the best polynomial of the same degree; the coefficients of the Chebyshev series from the values at those points, and the three-term recurrence that turns the series into powers of the variable.
- **Used in:** `@simulation/tool/ApproxCommand.cpp:86` (`terra approx`), whose output is `@simulation/src/core/constant/ApproxCoefficients.hpp`; the error function's four pieces, `@simulation/src/core/fn/ApproxErf.hpp:18`.
- **Checked by:** `terra approx` itself, which measures each kernel against CORE-MATH and fails over its bound; `@simulation/test/Approx.cpp`.
- **Approximations:** interpolation, not the minimax (Remez) polynomial: a kernel may need one degree more than the best polynomial would. The error function's split into four pieces, each interpolated in |x| − c about its middle c, is our own choice of intervals.

### Cody and Waite 1980: argument reduction with split constants
Cody, W. J., Jr., Waite, W. (1980). *Software Manual for the Elementary Functions*. Prentice-Hall, Englewood Cliffs, NJ. ISBN 978-0-13-822064-8 (unverified: ISBN from booksellers).
- **Model:** x − k·C reduced with C split into a leading part and corrections, so that the reduced argument keeps its relative accuracy; here with fused multiply-adds, ln 2 in two parts and π/2 in three.
- **Used in:** `@simulation/src/core/fn/Approx.hpp:105` (exp), `:123` (log; log2 and pow take the same split of x), `@simulation/src/core/fn/ApproxAngle.hpp:32` (sine, cosine and tangent).
- **Checked by:** `@simulation/test/Approx.cpp` (runs of neighbouring floats at every reduction boundary), `terra approx-check` (every float).

### Muller 2016: elementary functions
Muller, J.-M. (2016). *Elementary Functions: Algorithms and Implementation*, 3rd edition. Birkhäuser, Boston. doi:10.1007/978-1-4899-7983-4
- **Model:** the reductions behind each function: e^x as 2^k · e^r; log m through s = (m − 1)/(m + 1) and the odd series of 2 atanh s; x^y as 2^(y log2 x); tanh from e^(2x) − 1; atan above tan π/8 through atan((t − 1)/(t + 1)) and beyond 1 through π/2 − atan(1/t); tan as the quotient of the reduced sine and cosine; acos through asin √((1 − x)/2); the cube root from a polynomial start and Halley's iteration.
- **Used in:** `@simulation/src/core/fn/Approx.hpp`, `@simulation/src/core/fn/ApproxAngle.hpp`.
- **Checked by:** `@simulation/test/Approx.cpp`, `terra approx-check`.

### FDLIBM 1993: the hyperbolic sine from expm1
Sun Microsystems (1993). *FDLIBM 5.3*, `e_sinh.c` (SunSoft; freely distributable). https://netlib.org/fdlibm/e_sinh.c
- **Model:** sinh |x| = (E + E/(E + 1))/2 with E = e^|x| − 1 up to |x| = 22, which keeps its relative accuracy near 0 where (e^x − e^−x)/2 cancels; e^|x|/2 beyond, as e^(|x|/2) · e^(|x|/2)/2 near overflow.
- **Used in:** `@simulation/src/core/fn/Approx.hpp:183`.
- **Checked by:** `@simulation/test/Approx.cpp`, `terra approx-check` (every float).
- **Approximations:** the method and the overflow threshold only; the code and its expm1 are ours. FDLIBM takes e^|x|/2 up to ln(largest double) and the square of e^(|x|/2) above it; the code takes the square from 22 on, which doubles exp's error there (about 5e-14, measured).

### Estrin 1960: parallel polynomial evaluation
Estrin, G. (1960). Organization of computer systems — the Fixed Plus Variable structure computer. *Papers Presented at the May 3–5, 1960, Western Joint IRE-AIEE-ACM Computer Conference (IRE-AIEE-ACM '60 Western)*, 33–40. doi:10.1145/1460361.1460365
- **Model:** recursive pairwise grouping $p(t) = \sum_i (c_{2i} + c_{2i+1} t)(t^2)^i$ using explicit IEEE-754 `std::fma`, cutting polynomial latency chain depth logarithmically while preserving bit-identical rounding across macOS arm64 and Windows x64.
- **Used in:** `@simulation/src/core/fn/Approx.hpp:53` (`detail::horner`), evaluated across all Chebyshev kernels in `Approx.hpp`, `ApproxAngle.hpp` and `ApproxErf.hpp`.
- **Checked by:** `@simulation/test/Approx.cpp`, `terra approx-check`.

### IEEE 802.3 CRC-32 and Ziv and Lempel 1977: checkpoint integrity and block compression
IEEE Std 802.3 (1985; reaffirmed 2022). *IEEE Standard for Ethernet*, Section 3.2.9 (Frame Check Sequence, reflected polynomial `0xEDB88320`). https://standards.ieee.org/ieee/802.3/10422/

Ziv, J., Lempel, A. (1977). A universal algorithm for sequential data compression. *IEEE Transactions on Information Theory* 23(3), 337–343. doi:10.1109/TIT.1977.1055714
- **Model:** IEEE 802.3 reflected CRC-32 checksum (`0xEDB88320`) verifies payload integrity; sliding-window LZ77 literal/match token coding compresses binary planet checkpoint payloads without external runtime dependencies.
- **Used in:** `@simulation/src/core/fn/ByteCodec.cpp`, `@simulation/src/sphere/fn/SphereCheckpoint.cpp`.
- **Checked by:** `@simulation/test/GeologicalAgeSeek.cpp` (bit-identical round-trip + corruption rejection), `@app/test/NativeTests.cpp` (`CheckpointStore` corruption fallback).

### NIST DLMF 3.5 / Temme 2010: Gauss–Legendre quadrature
Olver, F. W. J., Olde Daalhuis, A. B., Lozier, D. W., Schneider, B. I., Boisvert, R. F., Clark, C. W., Miller, B. R., Saunders, B. V., Cohl, H. S., and McClain, M. A. (eds.). *NIST Digital Library of Mathematical Functions*, Section 3.5(v) (Gauss–Legendre quadrature; 2-point nodes $\pm 1/\sqrt{3} \approx \pm 0.5773502691896258$ and 8-point nodes/weights). https://dlmf.nist.gov/3.5#v
- **Model:** 2-point Gauss–Legendre rule integrating piecewise bilinear P–T mineral water capacity and mafic eclogite contraction across bracketed pressure/temperature intervals, plus 8-point Gauss–Legendre quadrature for variable-viscosity felsic channel flow profiles.
- **Used in:** `@simulation/src/petrology/fn/SlabDehydration.cpp` (`GaussOffset`), `@simulation/src/petrology/fn/MaficReaction.cpp` (`GaussOffset`), `@simulation/src/tectonics/fn/CrustProfile.cpp`, and `@simulation/src/tectonics/fn/FelsicChannelProfile.cpp`.

### Patankar 1980: Peclet-limited hybrid advection-diffusion discretization
Patankar, S. V. (1980). *Numerical Heat Transfer and Fluid Flow*. Hemisphere Publishing / Taylor & Francis, Washington, D.C., Chapter 5 (§5.2.3, Eq. 5.39). ISBN 0-89116-522-3.
- **Model:** finite-volume hybrid edge weights $w_{ij} = \max(a_e + \tfrac{1}{2} b_e,\; \max(0, b_e))$ eliminate upwind numerical diffusion for mesh Peclet number $\mathrm{Pe}_e \le 2$ while preserving a strictly non-negative M-matrix and discrete maximum principle for all $\mathrm{Pe}_e > 0$.
- **Used in:** `@simulation/src/ocean/fn/OceanIslandRule.cpp` (`solveBasinGyres`).
- **Checked by:** `@simulation/test/MultiResPreGatesContracts.cpp`.

### van der Vorst 1992: BiCGSTAB for non-symmetric sparse linear systems
van der Vorst, H. A. (1992). Bi-CGSTAB: A fast and smoothly converging variant of Bi-CG for the solution of nonsymmetric linear systems. *SIAM Journal on Scientific and Statistical Computing* 13(2), 631–644. doi:10.1137/0913035
- **Model:** right-preconditioned Jacobi-BiCGSTAB with fixed-block deterministic reductions solves the non-symmetric Stommel $\beta$-plane vorticity + Godfrey island-rule system to relative residual $< 10^{-8}$ bit-identically across worker counts.
- **Used in:** `@simulation/src/ocean/fn/OceanBiCGSTAB.cpp` (`solveOceanBiCGSTAB`).
- **Checked by:** `@simulation/test/MultiResPreGatesContracts.cpp`.

### Briggs, Henson, and McCormick 2000: Geometric Multigrid V-cycle preconditioning
Briggs, W. L., Henson, V. E., and McCormick, S. F. (2000). *A Multigrid Tutorial* (2nd ed.). SIAM, Philadelphia, PA. doi:10.1137/1.9780898719505
- **Model:** symmetric damped-Jacobi V-cycle over nested icosahedral dual grids ($L \to L-1 \to \dots \to L_2$) with exact linear prolongation $P$, exact area-weighted adjoint restriction $R = A_c^{-1} P^T A_f$, and exact coarse-level CG solve provides a strictly SPD preconditioner for fourth-order biharmonic flexural plate PCG with resolution-bounded iterations.
- **Used in:** `@simulation/src/isostasy/fn/FlexuralMultigrid.cpp`, `@simulation/src/isostasy/fn/FlexuralMultigridSetup.cpp`, `@simulation/src/isostasy/fn/FlexuralSolver.cpp`.
- **Checked by:** `@simulation/test/RheologyIsostasyBenchmarks.cpp`, `@simulation/test/MultiResPreGatesContracts.cpp`.

### Sinkhorn and Knopp 1967: biproportional matrix scaling
Sinkhorn, R., and Knopp, P. (1967). Concerning nonnegative matrices and doubly stochastic matrices. *Pacific Journal of Mathematics* 21(2), 343–348. doi:10.2140/pjm.1967.21.343 · https://msp.org/pjm/1967/21-2/pjm-v21-n2-p14-s.pdf
- **Model:** alternating row and column diagonal scaling of a nonnegative matrix with positive support converges to exact prescribed row and column marginals while preserving zero pattern and transpose symmetry.
- **Used in:** `@simulation/src/grid/fn/GridRemapPlan.cpp:139` (`normalizeOverlapPair`), tightening Sutherland–Hodgman spherical overlap areas to $< 10^{-14}$ on both intensive density and extensive stock conservation marginals.
- **Checked by:** `@simulation/test/PlanetaryGridsContracts.cpp`.

### Walderhaug 1996: kinetic modeling of quartz cementation
Walderhaug, O. (1996). Kinetic modeling of quartz cementation and porosity loss in deeply buried sandstone reservoirs. *AAPG Bulletin* 80(5), 731–745. doi:10.1306/64ED88A4-1724-11D7-8645000102C1865D
- **Model:** temperature-dependent Arrhenius quartz cementation kinetics ($E_a \approx 61\text{ kJ/mol}$, anchored at $4\text{ km}$ reference burial temperature $T_{\text{ref}} = 390\text{ K}$) drive burial diagenetic lithification of deeply buried sediments as a function of thermal history.
- **Used in:** `@simulation/src/petrology/fn/SedimentCompaction.cpp:96` (`sedimentDiagenesisShare`).
- **Checked by:** `@simulation/test/BasinCompaction.cpp`.
- **Approximations:** combines Walderhaug's Arrhenius temperature sensitivity at the $4\text{ km}$ diagenesis onset horizon with the fixed conductive relaxation scale $z_d^2 / \kappa$ inside a $C^1$-smooth separable ODE $dE/dt = -k(T)\,E^2 / z_c$ so arbitrary substep splits are analytically invariant while deep convergent sutures stay bounded.
