#pragma once

#include "hydrology/fn/Lake.hpp"

#include <cstdint>
#include <limits>
#include <span>
#include <tuple>
#include <vector>

namespace derivean::hydrology::detail {

struct Terrace {
    double floor;
    double volume;
    double area;
    double loss;
};

struct LakeBalance {
    double volume{};
    double drainage{};
    double runoffVolume{};
    double marineDebit{};
};

struct Spill {
    double level;
    int32_t a = -1, b = -1;
    int32_t outlet = -1;

    auto key() const { return std::tuple(level, a, b); }
};

struct Pond {
    LakeBasin basin;
    std::vector<Terrace> terraces;
    Spill spill{};
    LakeBalance water;
    double capacity{};
    double connectedAt = -std::numeric_limits<double>::infinity();
    double incomingRunoff{}, emittedRunoff{}, marineDebit{};
    int32_t parent{};
    bool settledThroughSplit{};
    bool joinedDuringStep{};
};

bool shallowFirst(const planet::Planet& planet, int32_t a, int32_t b);
std::vector<Terrace> lakeTerraces(const planet::Planet& planet, const LakeBasin& lake,
                                  std::span<const double> runoff, bool settling);
double capacityOf(const std::vector<Terrace>& terraces, double spill);
std::vector<Terrace>::const_iterator terraceAbove(const std::vector<Terrace>& terraces, double volume);
double integrateLake(const std::vector<Terrace>& terraces, double inflow, double capacity,
                     double limit, double volume, double& years);
double fundedVolume(double initial, double available);
LakeBalance balanceLake(const LakeBasin& lake, const std::vector<Terrace>& terraces,
                        double capacity, double dtYears, double& available, bool settling);
void placeLakeWater(planet::Planet& planet, const LakeBasin& lake, const std::vector<Terrace>& terraces,
                    double capacity, double volume);
double yearsToRecede(const Pond& pond, double targetVolume);

std::vector<Pond> localPonds(const planet::Planet& planet, const LakeBasin& outer, const LakeWater& water);
void locateSpill(const planet::Planet& planet, std::vector<Pond>& ponds, int32_t id,
                 const LakeBasin& outer, const LakeWater& water, bool settling);
LakeBalance combinePonds(planet::Planet& planet, std::vector<Pond>& ponds, const LakeBasin& outer,
                         const LakeWater& water, double& available, double dtYears, bool settling);

void exchangeLakeWater(planet::Planet& planet, std::span<double> evaporation,
                       std::span<double> riverAllowance, double netToLand);

} // namespace derivean::hydrology::detail
