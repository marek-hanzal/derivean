#pragma once

namespace derivean::engine::test {

// Verifies physical seismic wave propagation (P/S/Rayleigh arrival ordering, strict causality, attenuation,
// Kanamori Mw & bolide coupling, 1T == NT dt-invariance), strictly material-first brittle fissuring (cold dry rock
// has 0.000000 invented melt vs hot shallow-melt crust), coseismic Newmark (1965) rockfalls (zero rotated cubes,
// exact volume conservation, 0.000000 m Jolt collision parity), and strictly volume-conserving bolide splash and
// coseismic tsunami waves + liquid-landing ejecta conservation in LocalSurfaceFlowPatch.
[[nodiscard]] bool checkSeismicMechanics();

[[nodiscard]] bool checkSeismicNewmarkRockfallAndJoltParity();
[[nodiscard]] bool checkSeismicSplashTsunamiAndLiquidEjectaConservation();

} // namespace derivean::engine::test
