#include "sphere/fn/SphereMarine.hpp"

#include "geometry/constant/Sphere.hpp"
#include "sphere/fn/SphereWaterBasins.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace derivean::sim {
namespace {

double storedWater(std::span<const double> volumes) {
    // Keep the rounding bound independent of the grid resolution.
    double sum = 0.0, remainder = 0.0;
    for (const double volume : volumes) {
        const double next = sum + (volume - remainder);
        remainder = (next - sum) - (volume - remainder);
        sum = next;
    }
    return sum;
}

void selectReferenceOcean(SpherePlanet& planet, std::span<const double> head) {
    const IcoGrid& grid = *planet.grid;
    std::vector<int32_t> label(size_t(grid.cells), -1);
    std::vector<int32_t> basin;
    double largest = 0.0;
    int32_t first = -1;
    for (int32_t cell = 0; cell < grid.cells; ++cell) {
        if (head[cell] == DryWaterLevel || label[cell] >= 0) continue;
        basin.assign(1, cell);
        label[cell] = cell;
        double volume = 0.0;
        for (size_t k = 0; k < basin.size(); ++k) {
            const int32_t at = basin[k];
            volume += planet.marineCellM3[at];
            for (int s = 0; s < grid.degree[at]; ++s) {
                const int32_t next = grid.neighbors[at][s];
                if (label[next] >= 0 || head[next] != head[at]) continue;
                label[next] = cell;
                basin.push_back(next);
            }
        }
        if (volume > largest) {
            largest = volume;
            first = cell;
        }
    }
    // The one-head tide model uses the largest connected volume. Its choice
    // labels an existing body and never participates in moving water.
    planet.seaLevel = first < 0 ? DryWaterLevel : head[first];
    planet.marineSourceCell = first;
    for (int32_t cell = 0; cell < grid.cells; ++cell) {
        if (label[cell] < 0) continue;
        if (label[cell] == first) planet.oceanWet[cell] = 1;
        else planet.marinePoolLevel[cell] = head[cell];
    }
}

} // namespace

void settleSphereStandingWater(SpherePlanet& planet, bool calculateTides) {
    const IcoGrid& grid = *planet.grid;
    const auto n = size_t(grid.cells);
    planet.oceanWet.assign(n, 0);
    planet.marinePoolLevel.assign(n, DryWaterLevel);
    planet.seaLevel = DryWaterLevel;
    if (planet.freshwaterCellM3.empty()) {
        planet.freshwaterCellM3.resize(n);
        if (planet.freshwaterLevel.size() == n)
            for (size_t c = 0; c < n; ++c)
                planet.freshwaterCellM3[c] = std::max(0.0, planet.freshwaterLevel[c] - planet.elevation[c]) * grid.area[c];
    }
    planet.freshwaterLevel.resize(n, DryWaterLevel);
    planet.freshwaterVolume = 0.0;
    if (planet.surfaceWater <= 0.0 || n == 0) {
        planet.marineSourceCell = -1;
        std::fill(planet.marineCellM3.begin(), planet.marineCellM3.end(), 0.0);
        std::fill(planet.freshwaterCellM3.begin(), planet.freshwaterCellM3.end(), 0.0);
        std::fill(planet.freshwaterLevel.begin(), planet.freshwaterLevel.end(), DryWaterLevel);
        publishSphereMarineGeometry(planet, calculateTides);
        return;
    }

    std::vector<double> floor(planet.elevation.begin(), planet.elevation.end());
    std::vector<double> head(n);
    settleSphereWaterBasins(grid, floor, planet.marineCellM3, planet.freshwaterCellM3, head);
    for (size_t c = 0; c < n; ++c) {
        const bool fresh = planet.freshwaterCellM3[c] > 0.0;
        planet.freshwaterLevel[c] = fresh ? head[c] : DryWaterLevel;
        if (fresh) head[c] = DryWaterLevel;
    }
    planet.freshwaterVolume = storedWater(planet.freshwaterCellM3);
    const double stored = storedWater(planet.marineCellM3) + planet.freshwaterVolume;
    const double allowance = 1.0e-12 * std::max({planet.ledger.waterInventory, stored, planet.surfaceWater});
    if (std::abs(stored - planet.surfaceWater) > allowance)
        throw std::logic_error("standing water does not match the condensed inventory");
    // All physical transfers already happened at their source or sink. Close
    // the scalar phase reservoir against the spatial stock within roundoff.
    planet.surfaceWater = stored;
    selectReferenceOcean(planet, head);
    publishSphereMarineGeometry(planet, calculateTides);
}

void publishSphereMarineGeometry(SpherePlanet& planet, bool calculateTides) {
    const IcoGrid& grid = *planet.grid;
    planet.oceanMask.assign(size_t(grid.cells), 0.0f);
    WetTideMoments moments{};
    if (planet.seaLevel != DryWaterLevel) moments.radius = PlanetRadius + planet.seaLevel;
    for (int32_t cell = 0; cell < grid.cells; ++cell) {
        if (planet.oceanWet[cell]) {
            planet.oceanMask[cell] = 1.0f;
            if (!calculateTides) continue;
            const double area = grid.area[cell];
            const Vec3 u = grid.centre[cell];
            const double axes[]{u.x, u.y, u.z};
            moments.wetArea += area;
            for (int p = 0; p < 3; ++p) {
                moments.m1[p] += area * axes[p];
                for (int q = 0; q < 3; ++q) {
                    const double weight = area * axes[p] * axes[q];
                    moments.m2[p][q] += weight;
                    for (int r = 0; r < 3; ++r) moments.m3[p][q][r] += weight * axes[r];
                }
            }
        } else if (planet.marinePoolLevel[cell] == DryWaterLevel && planet.elevation[cell] <= planet.seaLevel + 180.0) {
            for (int k = 0; k < grid.degree[cell]; ++k) {
                if (!planet.oceanWet[grid.neighbors[cell][k]]) continue;
                planet.oceanMask[cell] = 1.0f;
                break;
            }
        }
    }
    if (moments.wetArea > 0.0) {
        const double inverseArea = 1.0 / moments.wetArea;
        for (int p = 0; p < 3; ++p) {
            moments.m1[p] *= inverseArea;
            for (int q = 0; q < 3; ++q) {
                moments.m2[p][q] *= inverseArea;
                for (int r = 0; r < 3; ++r) moments.m3[p][q][r] *= inverseArea;
            }
        }
    }
    planet.tideMoments = moments;
}

} // namespace derivean::sim
