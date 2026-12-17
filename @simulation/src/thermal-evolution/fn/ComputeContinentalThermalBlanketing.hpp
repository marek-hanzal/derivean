#pragma once

#include "matter/schema/MaterialFields.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"

#include <span>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::thermalEvolution {

// Maps buoyant continental crust thickness [m] to effective conductive thermal-blanketing resistance thickness [m]
// (Gurnis 1988; Coltice et al. 2007; Lenardic et al. 2011; Jordan 1978): thin nascent oceanic arcs (<= 3 km) carry
// zero blanketing while mature 15-40 km continental shields + depleted tectosphere keels add ~3-5x conductive lid
// resistance, choking surface heat loss over parked continents so the underlying mantle warms and inverts downwellings.
[[nodiscard]] double computeContinentalBlanketingResistanceMeters(double buoyantCrustThicknessMeters) noexcept;

// Computes per-mantle-column continental thermal-blanketing resistance thickness [m] either from an explicit caller
// span of buoyant continental crust thicknesses or directly from EOS-identified buoyant differentiated endmember crust
// in the outermost shell of MaterialFields (zero species-name hardcoding; exact 0.0 on unblanketed basalt/forsterite).
[[nodiscard]] std::vector<double> computeColumnContinentalBlanketingThicknessMeters(
    const world::MaterialFields& fields, std::span<const thermodynamics::ComponentLaw> laws,
    std::span<const double> explicitColumnContinentalCrustThicknessMeters = {}, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::thermalEvolution
