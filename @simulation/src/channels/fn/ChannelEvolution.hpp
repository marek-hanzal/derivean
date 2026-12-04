#pragma once

#include "channels/type/ChannelsContext.hpp"
#include "landform/type/Landform.hpp"
#include "tectonics/type/SurfaceExchange.hpp"

#include <memory>
#include <span>

namespace derivean::landform { struct LandformDrainage; }

namespace derivean::channels {

struct Channels;

// Width of a representative in-bank channel at the mean annual rate.
double channelWidth(double dischargeM3ps);

std::shared_ptr<Channels> evolveChannels(
    const ChannelEvolutionContext& ctx, const landform::Landform& bed, const Channels* previous,
    std::span<tectonics::SurfaceExchange> exchange, const landform::LandformDrainage* drainage, double years);

void limitChannels(const ChannelEvolutionContext& ctx, const landform::Landform& bed, Channels& channels);

} // namespace derivean::channels
