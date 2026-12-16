#pragma once

#include <cstddef>
#include <vector>

namespace derivean::simulation::thermalEvolution {

// Per-cell radiogenic heating powers decomposed by distinct isotope decay constant at the interval start,
// enabling exact analytic scaling across adaptive substeps without rescanning MaterialFields CSR storage.
struct CellRadiogenicModel {
    std::size_t cellCount = 0U;
    std::vector<double> decayConstantsPerSecond;
    // Mode-major layout: modeIndex * cellCount + cellIndex holds W at intervalBeginSeconds.
    std::vector<double> modePowersAtReferenceWatts;
};

} // namespace derivean::simulation::thermalEvolution
