#pragma once

#include "crustal-tectonics/fn/AdvanceBuoyantMeltColumn.hpp"
#include "crustal-tectonics/fn/BuoyantMeltSpeciesCatalog.hpp"
#include "crustal-tectonics/fn/ProbeUpperMantleMelt.hpp"
#include "crustal-tectonics/schema/CrustalTectonicsConfiguration.hpp"
#include "crustal-tectonics/schema/TectonicColumnDiagnostics.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"

#include <span>

namespace derivean::simulation::crustalTectonics {

struct BuoyantMeltRateSample {
    UpperMantleMeltProbe meltProbe{};
    double conduitTransmittance = 0.0;
    double excessMeltVolumeCubicMeters = 0.0;
    double darcyEruptionSpeedMetersPerSecond = 0.0;
};

// Evaluates local adjacent-layer (K-2 -> K-1) buoyant Darcy melt ascent speed and conduit transmittance
// directly against dense per-column species slices and pre-indexed EOS catalog entries.
[[nodiscard]] BuoyantMeltRateSample evaluateDenseBuoyantMeltColumnRate(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> states,
    const BuoyantMeltSpeciesCatalog& catalog, std::span<const double> sourceSpeciesMassesKilograms,
    std::span<const double> surfaceSpeciesMassesKilograms, const TectonicColumnDiagnostics& columnDiagnostics,
    const BuoyantMeltColumnContext& context, const CrustalTectonicsConfiguration& configuration,
    double minimumLocalSourceVolumeCubicMeters, bool updateSurfaceLid, BuoyantMeltColumnScratch& scratch);

} // namespace derivean::simulation::crustalTectonics
