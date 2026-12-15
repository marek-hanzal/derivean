#pragma once

#include "crustal-tectonics/schema/CrustalTectonicsConfiguration.hpp"
#include "crustal-tectonics/schema/TectonicSurfaceState.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"

#include <cstdint>
#include <span>

namespace derivean::simulation::crustalTectonics {

struct VolcanicColumnContext {
    std::uint32_t columnIndex = 0U;
    std::uint32_t surfaceCellIndex = 0U;
    std::uint32_t primarySourceCellIndex = 0U;
    double radialUpwellingSpeedMetersPerSecond = 0.0;
    double meanUpperMantleTemperatureKelvin = 0.0;
    double standardDeviationTemperatureKelvin = 0.0;
    double cohesionPascals = 0.0;
    double meanSurfaceVolumeCubicMeters = 0.0;
    double meanUpperMantleVolumeCubicMeters = 0.0;
    double totalPlanetMassKilograms = 0.0;
    double durationSeconds = 0.0;
};

struct VolcanicColumnOutcome {
    double eruptedMassKilograms = 0.0;
    double eruptedVolumeCubicMeters = 0.0;
    double eruptedMagmaTemperatureKelvin = 0.0;
    double energyResidualJoules = 0.0;
    bool massTransferred = false;
};

// Integrates buoyant Darcy partial-melt extraction and cold basal crust return for one volcanic column
// using adaptive per-column substeps that update live source temperature, melt fraction, and smooth
// conduit transmittance so cumulative erupted mass converges across time-step subdivisions.
[[nodiscard]] VolcanicColumnOutcome advanceVolcanicColumn(world::MaterialFields& fields,
                                                          std::span<const thermodynamics::ThermodynamicState> states,
                                                          std::span<const thermodynamics::ComponentLaw> laws,
                                                          const TectonicColumnDiagnostics& columnDiagnostics,
                                                          const VolcanicColumnContext& context,
                                                          const CrustalTectonicsConfiguration& configuration);

} // namespace derivean::simulation::crustalTectonics
