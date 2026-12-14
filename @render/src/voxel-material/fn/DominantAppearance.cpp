#include "voxel-material/fn/DominantAppearance.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "voxel-material/constant/AppearancePrecision.hpp"
#include <algorithm>
#include <cstddef>
#include <vector>

namespace derivean::render {
namespace {
using ExposureIterator = std::span<const AppearanceExposure>::iterator;
using FractionOrder = std::span<const ExposureIterator>;

bool tiedArea(double area, double largestArea) {
    return largestArea - area <= relativeAppearanceAreaRoundoff * largestArea;
}

ExposureIterator representative(FractionOrder window) {
    const auto weight = [](ExposureIterator entry) {
        return entry->largestPointAreaSquareMeters;
    };
    auto selected = *std::ranges::max_element(window, {}, weight);
    const double largestPatch = weight(selected);
    for (const auto entry : window) {
        if (entry < selected && tiedArea(weight(entry), largestPatch)) {
            selected = entry;
        }
    }
    return selected;
}

void measureWindows(FractionOrder ordered, ExposureIterator first, double lowerKelvin,
                    std::span<double> bestAreaBySource, double& largestArea) {
    world::CompensatedSum area;
    std::size_t sourcesAtLowerTemperature = 0;
    auto end = ordered.begin();
    for (auto begin = ordered.begin(); begin != ordered.end(); ++begin) {
        const double lowerFraction = (*begin)->source.liquidVolumeFraction;
        while (end != ordered.end() &&
               (*end)->source.liquidVolumeFraction - lowerFraction <= appearanceInputResolution) {
            world::accumulate(area, (*end)->areaSquareMeters);
            sourcesAtLowerTemperature += (*end)->source.temperatureKelvin == lowerKelvin;
            ++end;
        }
        // Visit each window at its actual minima. Slide the fraction edge without counting any patch twice.
        if (sourcesAtLowerTemperature > 0 &&
            (begin == ordered.begin() || (*(begin - 1))->source.liquidVolumeFraction != lowerFraction)) {
            const double areaSquareMeters = world::combined(area);
            largestArea = std::max(largestArea, areaSquareMeters);
            if (tiedArea(areaSquareMeters, largestArea)) {
                const auto source = representative(FractionOrder(begin, end));
                auto& best = bestAreaBySource[static_cast<std::size_t>(source - first)];
                best = std::max(best, areaSquareMeters);
            }
        }
        world::accumulate(area, -(*begin)->areaSquareMeters);
        sourcesAtLowerTemperature -= (*begin)->source.temperatureKelvin == lowerKelvin;
    }
}
} // namespace

VoxelMaterialSource dominantAppearance(std::span<const AppearanceExposure> exposures) {
    std::vector<double> bestAreaBySource(exposures.size());
    std::vector<ExposureIterator> ordered;
    ordered.reserve(exposures.size());
    double largestArea = 0;
    for (auto begin = exposures.begin(); begin != exposures.end();) {
        const double lowerKelvin = begin->source.temperatureKelvin;
        const double resolutionKelvin = appearanceInputResolution * lowerKelvin;
        const auto end = std::partition_point(begin, exposures.end(), [&](const auto& entry) {
            return entry.source.temperatureKelvin - lowerKelvin <= resolutionKelvin;
        });

        ordered.clear();
        for (auto entry = begin; entry != end; ++entry) {
            ordered.push_back(entry);
        }
        std::ranges::sort(ordered, [](auto left, auto right) {
            const double leftFraction = left->source.liquidVolumeFraction;
            const double rightFraction = right->source.liquidVolumeFraction;
            return leftFraction < rightFraction || (leftFraction == rightFraction && left < right);
        });
        measureWindows(ordered, exposures.begin(), lowerKelvin, bestAreaBySource, largestArea);
        do {
            ++begin;
        } while (begin != exposures.end() && begin->source.temperatureKelvin == lowerKelvin);
    }

    // The eligibility threshold only increases. A window discarded earlier cannot tie the final maximum.
    const auto best = std::ranges::find_if(bestAreaBySource, [&](double area) {
        return tiedArea(area, largestArea);
    });
    return exposures[static_cast<std::size_t>(best - bestAreaBySource.begin())].source;
}
} // namespace derivean::render
