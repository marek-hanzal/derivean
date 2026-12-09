#pragma once

#include "floating-elastic-strip/schema/FloatingElasticStripResponse.hpp"

#include <cstddef>

namespace derivean::simulation::localStripPressure {

struct LocalStripPressureReading {
    std::size_t loadedCellIndex;
    std::size_t cutFaceIndex;
    double appliedPressurePascals;
    double reservoirPressurePascals;
    double intactForceAcrossFaceNewtons;
    double openForceAcrossFaceNewtons;
    floatingElasticStrip::FloatingElasticStripResponse intact;
    floatingElasticStrip::FloatingElasticStripResponse open;
};

} // namespace derivean::simulation::localStripPressure
