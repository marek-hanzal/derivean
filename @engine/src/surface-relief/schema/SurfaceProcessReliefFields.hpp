#pragma once

#include "column-aeolian/schema/ColumnAeolianTransportSnapshot.hpp"
#include "column-climate/schema/PlanetaryOceanCirculationField.hpp"
#include "column-hydrosphere/schema/ColumnHydrologicDrainageSnapshot.hpp"
#include "column-hydrosphere/schema/PlanetarySurfaceWindField.hpp"
#include "column-tectonics/schema/ColumnDeformationFieldSnapshot.hpp"

#include <cstddef>
#include <limits>
#include <memory>
#include <vector>

namespace derivean::simulation::planetColumns {
struct PlanetColumns;
} // namespace derivean::simulation::planetColumns

namespace derivean::engine::regionalLandscape {
class RegionalLandscapeCache;
} // namespace derivean::engine::regionalLandscape

namespace derivean::engine::surfaceExplorer {

// Authoritative read-only per-column tectonic, wind, hydrologic, cryosphere, and aeolian process fields derived
// deterministically from committed PlanetColumns state without mutating simulation matter.
struct SurfaceProcessReliefFields {
    bool valid = false;
    bool hasActiveMultiscaleLandforms = false;
    bool hasAtmosphere = false;
    bool hasSurfaceHydrosphere = false;
    float oxygenPartialPressurePascals = 0.0f;
    double environmentalLapseRateKelvinPerMeter = 0.0;
    double referenceBaseElevationMeters = std::numeric_limits<double>::quiet_NaN();
    simulation::columnTectonics::ColumnDeformationFieldSnapshot deformation{};
    simulation::columnHydrosphere::PlanetarySurfaceWindField surfaceWind{};
    simulation::columnHydrosphere::ColumnHydrologicDrainageSnapshot drainage{};
    simulation::columnAeolian::ColumnAeolianTransportSnapshot aeolian{};
    std::shared_ptr<const simulation::columnClimate::PlanetaryOceanCirculationField> oceanCirculation;
    std::shared_ptr<const simulation::planetColumns::PlanetColumns> sourceColumns;
    std::shared_ptr<regionalLandscape::RegionalLandscapeCache> regionalLandscapeCache;
    std::vector<float> cellSurfaceIronMassFraction;
    std::vector<float> cellBasaltFreshness;
    std::vector<float> cellCoarseSiliciclasticThicknessMeters;
    std::vector<float> cellFineSiliciclasticThicknessMeters;
    std::vector<float> cellCarbonateThicknessMeters;
    std::vector<float> cellBiogenicCarbonateThicknessMeters;
    std::vector<float> cellEvaporiteThicknessMeters;
    std::vector<float> cellSedimentLithificationFraction;
    std::vector<float> cellMaficVolcanicEdificeThicknessMeters;
    std::vector<float> cellFelsicVolcanicEdificeThicknessMeters;
    std::vector<float> cellGlacialErosionDepthMeters;
    std::vector<float> cellSoilThicknessMeters;
    std::vector<float> cellVegetationBiomassKilogramsPerSquareMeter;
    std::vector<float> cellTopographicReliefSlope;
    std::vector<float> cellTopographicLaplacianPerMeter;
    std::vector<float> cellDrainageAreaRatio;

    [[nodiscard]] std::size_t columnCount() const noexcept {
        return deformation.columnCount();
    }
};

} // namespace derivean::engine::surfaceExplorer
