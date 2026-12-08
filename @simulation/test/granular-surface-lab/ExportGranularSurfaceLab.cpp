#include "granular-material/constant/AquariumSandReference.hpp"
#include "granular-surface-lab/constant/GranularSurfaceLabReference.hpp"
#include "granular-surface-lab/fn/MakeGranularSurfaceLab.hpp"
#include "granular-surface/fn/MeasureGranularSurface.hpp"
#include "granular-surface/fn/RelaxGranularSurface.hpp"

#include <algorithm>
#include <cstdio>
#include <utility>

int main() {
    using namespace derivean::simulation;
    using namespace derivean::simulation::granularSurfaceLab;
    const auto lab = makeGranularSurfaceLab();
    constexpr auto& material = granularMaterial::referenceAquariumSand;
    const double massPerHeight = granularLabGeometry.cellAreaSquareMeters * material.bulkDensityKilogramsPerCubicMeter;
    auto state = lab.initial;

    std::printf("{\"spacingMillimeters\":%.17g,\"cells\":[", granularLabPitchMeters * 1000.0);
    for (std::size_t cellIndex = 0; cellIndex < lab.cells.size(); ++cellIndex) {
        const auto [column, row] = lab.cells[cellIndex];
        std::printf("%s[%d,%d]", cellIndex == 0 ? "" : ",", column, row);
    }
    std::printf("],\"steps\":[\n");
    for (std::size_t step = 0; step < granularLabStepBudget; ++step) {
        const auto readings = granularSurface::measureGranularSurface(granularLabGeometry, material, state);
        auto next = granularSurface::relaxGranularSurface(granularLabGeometry, material, lab.faces, state);
        if (!readings || !next) {
            std::fprintf(stderr, "Granular surface lab failed at step %zu.\n", step);
            return 1;
        }
        std::printf("%s{\"heightMillimeters\":[", step == 0 ? "" : ",\n");
        for (std::size_t cellIndex = 0; cellIndex < lab.cells.size(); ++cellIndex) {
            std::printf("%s%.17g", cellIndex == 0 ? "" : ",", (state.cellMassKilograms[cellIndex] / massPerHeight) * 1000.0);
        }
        std::printf("],\"potentialMillijoules\":%.17g,\"dissipatedMillijoules\":%.17g,\"totalGrams\":%.17g}",
            readings->gravitationalEnergyJoules * 1000.0, state.dissipatedEnergyJoules * 1000.0, readings->totalMassKilograms * 1000.0);
        if (std::ranges::all_of(next->faceTransferKilograms, [](double transfer) { return transfer == 0.0; })) {
            std::printf("\n]}\n");
            return std::ferror(stdout) != 0 ? 1 : 0;
        }
        state = std::move(*next);
    }
    std::fprintf(stderr, "Granular surface lab exceeded its step budget.\n");
    return 1;
}
