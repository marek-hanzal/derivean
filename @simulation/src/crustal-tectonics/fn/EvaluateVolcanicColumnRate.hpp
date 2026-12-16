#pragma once

#include "crustal-tectonics/fn/AdvanceVolcanicColumn.hpp"
#include "crustal-tectonics/fn/ProbeUpperMantleMelt.hpp"
#include "crustal-tectonics/fn/VolcanicSpeciesCatalog.hpp"
#include "crustal-tectonics/schema/CrustalTectonicsConfiguration.hpp"
#include "crustal-tectonics/schema/TectonicColumnDiagnostics.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"

#include <span>

namespace derivean::simulation::crustalTectonics {

struct VolcanicRateSample {
    UpperMantleMeltProbe meltProbe{};
    double conduitTransmittance = 0.0;
    double excessMeltVolumeCubicMeters = 0.0;
    double darcyEruptionSpeedMetersPerSecond = 0.0;
};

// Evaluates local adjacent-layer (K-2 -> K-1) buoyant Darcy melt ascent speed and conduit transmittance
// directly against dense per-column species slices and pre-indexed EOS catalog entries.
[[nodiscard]] VolcanicRateSample evaluateDenseVolcanicColumnRate(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> states,
    const VolcanicSpeciesCatalog& catalog, std::span<const double> sourceSpeciesMassesKilograms,
    std::span<const double> surfaceSpeciesMassesKilograms, const TectonicColumnDiagnostics& columnDiagnostics,
    const VolcanicColumnContext& context, const CrustalTectonicsConfiguration& configuration,
    double minimumLocalSourceVolumeCubicMeters, bool updateSurfaceLid, VolcanicColumnScratch& scratch);

} // namespace derivean::simulation::crustalTectonics
