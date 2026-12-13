#pragma once

#include "ui/binding/fn/SetDocumentElementText.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-grid/fn/Panel.hpp"
#include "world-material/fn/TransportedStock.hpp"

#include <algorithm>
#include <array>
#include <format>
#include <map>
#include <string>
#include <utility>

namespace derivean::application::ui {

// Portions from the same source can arrive through different sides. Rank their
// combined mass without counting the original stock or explicit inserts as arrivals.
inline void publishAdvectedMass(Rml::ElementDocument& document, const world::MaterialView& view) {
    using Origin = std::pair<world::VolumeAddress, std::size_t>;
    std::map<Origin, double> origins;
    double totalKilograms = 0.;
    double advectedKilograms = 0.;
    for (const auto& portion : view.portions) {
        const double mass = world::massKilograms(portion.balance);
        totalKilograms += mass;
        if (world::transportedStock(view, portion)) {
            origins[{portion.origin, portion.originEvent}] += mass;
            advectedKilograms += mass;
        }
    }

    const auto summary = std::format("Advected {:.4g} of {:.4g} kg · {} {}", advectedKilograms, totalKilograms,
                                     origins.size(), origins.size() == 1 ? "origin" : "origins");
    setDocumentElementText(document, "advected-summary", summary.c_str());

    constexpr std::array labels{"advected-first-origin", "advected-second-origin"};
    std::array<std::pair<Origin, double>, labels.size()> largest;
    const auto end = std::partial_sort_copy(origins.begin(), origins.end(), largest.begin(), largest.end(),
                                            [](const auto& left, const auto& right) {
                                                return left.second > right.second;
                                            });
    for (auto entry = largest.begin(); entry != largest.end(); ++entry) {
        std::string source;
        if (entry < end) {
            const auto& [address, event] = entry->first;
            const auto cell =
                world::surfaceIndex(view.inventory->grid->panelWidth, address.block, address.root[0], address.root[1]);
            source = std::format("From cell {} · shell {} · {:.4g} kg", cell, address.root[2], entry->second);
            if (view.inventory->events.size() > 1) {
                source += std::format(" · {}", view.inventory->events.at(event));
            }
        }
        setDocumentElementText(document, labels[entry - largest.begin()], source.c_str());
    }
}

} // namespace derivean::application::ui
