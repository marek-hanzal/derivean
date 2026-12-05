#pragma once

#include "channels/type/ChannelsContext.hpp"
#include "landform/type/Landform.hpp"
#include "tectonics/type/SurfaceExchange.hpp"

#include <array>
#include <memory>
#include <span>
#include <vector>

namespace derivean::core { class Workers; }
namespace derivean::landform { struct LandformDrainage; }

namespace derivean::channels {

struct Channels;

// Width of a representative in-bank channel at the mean annual rate.
double channelWidth(double dischargeM3ps);

// Total bulk volume (m³) per layer carved by active analytical channels, grouped by owning coarse cell.
std::vector<std::array<double, 4>> channelCutBulkByOwner(const grid::IcoGrid& grid, const Channels& channels);

std::shared_ptr<Channels> evolveChannels(
    const ChannelEvolutionContext& ctx, const landform::Landform& bed, const Channels* previous,
    std::span<tectonics::SurfaceExchange> exchange, const landform::LandformDrainage* drainage,
    double years, core::Workers* workers = nullptr);

void limitChannels(const ChannelEvolutionContext& ctx, const landform::Landform& bed, Channels& channels);

} // namespace derivean::channels
