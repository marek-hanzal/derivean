#pragma once

namespace derivean::petrology {

// Bingham rheology for lava emplacement: yield strength expressed as length (τ / ρg).
// Lava stiffens as it cools along its flow path, stalling the flow and thickening its front.
struct Rheology {
    float yieldHot{};      // m, as it leaves the vent
    float yieldCold{};     // m, once it has set
    float sheet{};         // m, thickness of a single flow unit
    float coolLength{};    // m of travel over which it sets
    float stopped{};       // m, yield strength of a single stopped flow unit
};

// Stopped flows (Hulme 1974, table 3; density 2000 kg/m³): basalts geometric mean ~0.15 m,
// andesites geometric mean ~1.05 m (docs/credits/volcanism.md).
inline constexpr Rheology BasaltLava{0.15f, 1.2f, 8.0f, 26000.0f, 0.15f};
inline constexpr Rheology AndesiteLava{0.6f, 45.0f, 35.0f, 9000.0f, 1.05f};

// Deposit thickness (m) above which hot pyroclastic density current deposits weld into ignimbrite.
inline constexpr float WeldDepth = 2.0f;

// Partition of erupted magma volume into lava, proximal cone fallout, pyroclastic flows, and ash.
struct Style {
    float lava{}, cone{}, flows{}, ash{};
};

inline constexpr Style BasaltStyle{0.97f, 0.0f, 0.0f, 0.03f};
inline constexpr Style AndesiteStyle{0.40f, 0.20f, 0.20f, 0.20f};

// Proximal tephra fallout scaling around a vent: exponential thinning with e-folding length
// ConeLength * volume^(1/3) and central vent hollow VentShare * length.
inline constexpr double ConeLength = 0.38;
inline constexpr double VentShare = 0.4;

} // namespace derivean::petrology
