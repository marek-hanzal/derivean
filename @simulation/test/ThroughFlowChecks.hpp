#pragma once

#include "SimulationTestSupport.hpp"
#include "world-advection/fn/Deliver.hpp"
#include "world-material/fn/TransportedStock.hpp"
#include <algorithm>

namespace derivean::simulation::test::separated {

inline world::MaterialPortion stock(unsigned column, unsigned plane, int mass) {
    world::MaterialPortion portion;
    portion.identifier = column + 1;
    portion.origin.root = {column, 0, plane};
    portion.balance = {mass, mass * (10 + column), {mass, -2 * mass, 3 * mass}};
    return portion;
}

using Stocks = std::vector<world::MaterialPortion>;

inline bool passThrough(int amount, int intervals) {
    world::MaterialInventory inventory;
    inventory.nextIdentifier = 4;
    Stocks inlet{stock(0, 3, 32)}, middle{stock(1, 3, 8)}, outlet{stock(2, 3, 8)};
    const auto owner = middle.front().origin;
    for (int step = 0; step < intervals; ++step) {
        std::vector<world::Delivery> incoming, outgoing;
        std::size_t firstIncoming = 0, firstOutgoing = 0;
        world::MaterialBalance drawn{}, moved{};
        Stocks center, end;
        if (!world::dispatch(inlet, inlet.front().origin, owner, 1, 0, amount, incoming, firstIncoming, drawn) ||
            !world::dispatch(middle, owner, outlet.front().origin, 1, 0, amount, outgoing, firstOutgoing, moved) ||
            !world::receiveStock(inventory, owner, middle, {{incoming, firstIncoming}}, center) ||
            !world::receiveStock(inventory, outlet.front().origin, outlet, {{outgoing, firstOutgoing}}, end)) {
            return false;
        }
        middle.swap(center);
        outlet.swap(end);
        const world::MaterialView view{.owner = owner, .portions = middle};
        if (world::advectedMassFraction(view) != std::min(1., (step + 1) * amount / 8.)) {
            return false;
        }
    }
    const int swept = intervals * amount;
    return inlet.front().balance == stock(0, 3, 32 - swept).balance && middle.size() == 1 &&
           middle.front().origin == inlet.front().origin && middle.front().balance == stock(0, 3, 8).balance &&
           outlet.size() == 3 && outlet.front().balance == stock(2, 3, 8).balance && outlet[1].origin == owner &&
           outlet[1].balance == stock(1, 3, 8).balance && outlet[2].origin == inlet.front().origin &&
           outlet[2].balance == stock(0, 3, swept - 8).balance;
}

inline bool splitInlet(int intervals) {
    world::MaterialInventory inventory;
    inventory.nextIdentifier = 4;
    Stocks destination{stock(0, 3, 10000)};
    const auto owner = destination.front().origin;
    std::array sources{stock(1, 3, 1600), stock(2, 4, 1600)};
    for (int step = 0; step < intervals; ++step) {
        std::vector<world::Delivery> incoming;
        std::size_t first = 0;
        for (auto& source : sources) {
            world::MaterialBalance moved{};
            if (!world::dispatch({&source, 1}, source.origin, owner, 1, 0, 800 / intervals, incoming, first, moved)) {
                return false;
            }
        }
        Stocks next;
        if (!world::receiveStock(inventory, owner, destination, {{incoming, first}}, next)) {
            return false;
        }
        destination.swap(next);
    }
    if (destination.size() != 3) {
        return false;
    }
    for (auto& source : sources) {
        std::vector<world::Delivery> returned;
        std::size_t first = 0;
        world::MaterialBalance moved{};
        if (!world::dispatch(destination, owner, source.origin, 0, 1, 800, returned, first, moved) ||
            returned.size() != 1 || returned.front().portion.origin != source.origin || moved != source.balance) {
            return false;
        }
    }
    return destination.front().balance == stock(0, 3, 10000).balance;
}

inline bool parallelTurnover(int intervals) {
    world::MaterialInventory inventory;
    inventory.nextIdentifier = 5;
    Stocks middle{stock(0, 3, 1024)}, outlet{stock(3, 3, 2048)};
    const auto owner = middle.front().origin;
    std::array sources{stock(1, 3, 2048), stock(2, 4, 2048)};
    for (int step = 0; step < 2 * intervals; ++step) {
        std::vector<world::Delivery> incoming, outgoing;
        std::size_t firstIncoming = 0, firstOutgoing = 0;
        world::MaterialBalance drawn{}, moved{};
        for (auto& source : sources) {
            if (!world::dispatch({&source, 1}, source.origin, owner, 1, 0, 512 / intervals, incoming, firstIncoming,
                                 drawn)) {
                return false;
            }
        }
        Stocks center, end;
        if (!world::dispatch(middle, owner, outlet.front().origin, 1, 0, 1024 / intervals, outgoing, firstOutgoing,
                             moved) ||
            !world::receiveStock(inventory, owner, middle, {{incoming, firstIncoming}}, center) ||
            !world::receiveStock(inventory, outlet.front().origin, outlet, {{outgoing, firstOutgoing}}, end)) {
            return false;
        }
        middle.swap(center);
        outlet.swap(end);
    }
    if (middle.size() != 2 || outlet.size() != 4 || outlet[1].balance != stock(0, 3, 1024).balance) {
        return false;
    }
    for (const auto& source : sources) {
        const auto expected = stock(source.origin.root[0], source.origin.root[2], 512);
        for (const auto* contents : {&middle, &outlet}) {
            const auto part = std::ranges::find(*contents, source.origin, &world::MaterialPortion::origin);
            if (part == contents->end() || part->balance != expected.balance) {
                return false;
            }
        }
    }
    return true;
}

inline void checkThroughFlow(int& failures) {
    for (int intervals : {1, 2, 4, 8, 128}) {
        requireSimulationCondition(failures, parallelTurnover(intervals),
                                   "Equal streams cross two full volumes without segregation");
    }
    requireSimulationCondition(failures, passThrough(2, 8),
                               "Two host volumes cross the cell, with every count retained");
    requireSimulationCondition(failures, passThrough(3, 6), "A debit crosses the old host into a prior inlet");
    requireSimulationCondition(failures, passThrough(8, 2), "Complete turnover promotes frozen incoming stock");
    requireSimulationCondition(failures, splitInlet(1) && splitInlet(8),
                               "Parallel inlet strips stay separate on reversal");
}
} // namespace derivean::simulation::test::separated
