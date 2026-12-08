#pragma once

// Division-only depth floor for velocity and basal-drag denominators; never applied to authoritative fluid depth (#131).
static const float kVelocityDivisionDepthFloorMeters = 1.0e-3;
// Hydrodynamic cutoff for momentum retention and faces between two near-dry columns (#131).
static const float kDryDepthThresholdMeters = 1.0e-12;
// FP32-safe donor total-outflow budget fraction (1 - epsilon = 0.9999 < 1) for Zalesak (1979) FCT-style
// multidimensional donor-sum positivity limiting across all 4 cardinal faces (#131).
// Guarantees h_next >= h - 0.9999 * h_mobile >= 0 unconditionally while remaining strictly inactive (scale == 1.0)
// whenever dt * sum_4(max(outflow, 0)) / dx <= 0.9999 * h_mobile: inactive for all 1D unidirectional flows up to
// CFL <= 0.9999 and for all 2D four-face outflows with CFL_east + CFL_north <= 0.9999 (CFL_max <= 0.49995,
// covering the entire 2D explicit Rusanov CFL <= 0.5 stability region and the 0.30 dispatch target).
static const float kDonorTotalOutflowFraction = 0.9999;
// Exact workgroup fast-path CFL threshold (0.499 < 0.5 * 0.9999 = 0.49995): because every Rusanov opposite-face
// outflow pair satisfies max(F_east, 0) + max(-F_west, 0) <= h_mobile * a_tile, when every cell in the padded
// tile has max(|u|, |v|) + sqrt(g * h_mobile) <= 0.499 * dx / dt, total 4-face outflow <= 0.998 * h_mobile * dx / dt
// < 0.9999 * h_mobile * dx / dt, so every cell in the workgroup has donorOutflowScale == 1.0 bit-identically (#131).
static const float kWorkgroupPositivityFastPathCourantLimit = 0.499;
