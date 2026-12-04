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

bool shallowFirst(const HydrologyContext& ctx, int32_t a, int32_t b);
std::vector<Terrace> lakeTerraces(const HydrologyContext& ctx, const LakeBasin& lake,
                                  std::span<const double> runoff, bool settling);
double capacityOf(const std::vector<Terrace>& terraces, double spill);
std::vector<Terrace>::const_iterator terraceAbove(const std::vector<Terrace>& terraces, double volume);
double integrateLake(const std::vector<Terrace>& terraces, double inflow, double capacity,
                     double limit, double volume, double& years);
double fundedVolume(double initial, double available);
LakeBalance balanceLake(const LakeBasin& lake, const std::vector<Terrace>& terraces,
                        double capacity, double dtYears, double& available, bool settling);
void placeLakeWater(HydrologyContext& ctx, const LakeBasin& lake, const std::vector<Terrace>& terraces,
                    double capacity, double volume);
double yearsToRecede(const Pond& pond, double targetVolume);

std::vector<Pond> localPonds(const HydrologyContext& ctx, const LakeBasin& outer, const LakeWater& water);
void locateSpill(const HydrologyContext& ctx, std::vector<Pond>& ponds, int32_t id,
                 const LakeBasin& outer, const LakeWater& water, bool settling);
LakeBalance combinePonds(HydrologyContext& ctx, std::vector<Pond>& ponds, const LakeBasin& outer,
                         const LakeWater& water, double& available, double dtYears, bool settling);

void exchangeLakeWater(HydrologyContext& ctx, std::span<double> evaporation,
                       std::span<double> riverAllowance, double netToLand);

} // namespace derivean::hydrology::detail
