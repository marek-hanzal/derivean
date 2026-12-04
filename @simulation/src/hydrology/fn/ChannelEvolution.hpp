#pragma once

#include "geomorphology/type/Landform.hpp"
#include "tectonics/type/SurfaceExchange.hpp"

#include <memory>
#include <span>

namespace derivean::planet { struct Planet; }
namespace derivean::geomorphology { struct LandformDrainage; }

namespace derivean::hydrology {

struct Channels;

// Width of a representative in-bank channel at the mean annual rate.
double channelWidth(double dischargeM3ps);

std::shared_ptr<Channels> evolveChannels(
    const planet::Planet& planet, const geomorphology::Landform& bed, const Channels* previous,
    std::span<tectonics::SurfaceExchange> exchange, const geomorphology::LandformDrainage* drainage, double years);

void limitChannels(const planet::Planet& planet, const geomorphology::Landform& bed, Channels& channels);

} // namespace derivean::hydrology
