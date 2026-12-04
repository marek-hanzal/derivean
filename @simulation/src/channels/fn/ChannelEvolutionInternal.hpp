#pragma once

#include "channels/fn/ChannelEvolution.hpp"
#include "channels/type/Channels.hpp"
#include "landform/fn/LandformFlow.hpp"
#include "petrology/constant/Crust.hpp"

#include <array>
#include <cstdint>
#include <span>

namespace derivean::grid { struct DetailGrid; }

namespace derivean::channels::detail {

inline constexpr std::array<double, 4> ChannelBulk{
    1.0, 1.0,
    petrology::FelsicDensity / petrology::SedimentDensity,
    petrology::BasaltDensity / petrology::SedimentDensity,
};

struct BedCapacity {
    std::array<double, 4> layers;
    double dryMargin, wetMargin;
    double head;
    bool stable{};
};

struct ChannelCandidate {
    Channel reach;
    double cutAreaM2{};
    double maximumDepthM{};
};

BedCapacity channelBedCapacity(const ChannelEvolutionContext& ctx, const landform::Landform& bed,
                               std::span<const int32_t> faces);
bool constrainChannel(Channel& reach, const BedCapacity& stock);
void moveChannel(const ChannelEvolutionContext& ctx, Channel& reach, double years, int32_t& hint);
ChannelCandidate makeChannelCandidate(const grid::DetailGrid& detail,
                                      const landform::LandformDrainage& drain, int32_t a);

} // namespace derivean::channels::detail
