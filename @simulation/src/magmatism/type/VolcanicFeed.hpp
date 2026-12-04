#pragma once

namespace derivean::magmatism {

struct VolcanicFeed {
    double extrusiveM3S{}; // basalt-equivalent m³/s of new magma supplied to surface in the committed step
    double arcM3S{};       // part of that volume rate supplied by hydrous wedge melting

    bool operator==(const VolcanicFeed&) const = default;
};

} // namespace derivean::magmatism
