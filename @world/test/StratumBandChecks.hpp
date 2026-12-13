#pragma once

#include "StratumChecks.hpp"

namespace derivean::simulation::test::strata {

inline void checkEntryBands(int& failures) {
    auto inventory = stock();
    constexpr VolumeAddress lowerDonor{0, {0, 1, 3}};
    constexpr VolumeAddress upperDonor{0, {0, 1, 4}};
    // The inflow fills exactly the negative half of the symmetric panel.
    // The volume ratio (4³ - 3³) / (6³ - 3³) sets its internal cap at 4 Mm.
    const double unit = .5 * volumeCubicMeters(*inventory.grid, shell) / 189.;
    auto lower = arriving(lowerDonor, 0, 37. * unit);
    auto upper = arriving(upperDonor, 0, 152. * unit);
    lower.portion.entryRadialIndex = 3;
    upper.portion.entryRadialIndex = 4;
    requireSimulationCondition(failures, assignMaterial(inventory, shell, std::array{portion(shell), upper, lower}),
                               "Two donor intervals share one angular face in reverse ordinal order");
    const auto direction = normalizeVector({1., -.125, 0.});
    for (double offset : {-1., 1.}) {
        const auto expected = offset < 0. ? 2u : 1u;
        const auto cube = probeCube(*inventory.grid, direction, 2.e6 - offset,
                                    {.edgeMeters = .125, .yawDegrees = 18., .pitchDegrees = 30.});
        const auto sample = sampleMaterial(inventory, {}, cube);
        requireSimulationCondition(
            failures,
            owns(inventory, shell, cube.centerMeters, expected) && sample && sample->shares.size() == 1 &&
                sample->shares.front().region.owners == std::vector{PortionAddress{shell, expected}},
            "Point and rotated voxel select the donor at the probed height");
    }
    const auto seam = probeCube(*inventory.grid, direction, 2.e6, {.edgeMeters = .125, .pitchDegrees = 30.});
    const auto intersection = sampleMaterial(inventory, {}, seam);
    requireSimulationCondition(failures,
                               intersection && intersection->shares.size() == 2 && intersection->contacts.size() == 1,
                               "The two donor bands touch across one spherical cap");
    if (intersection) {
        requireSimulationNear(failures, "Inclined donor cap", areaOf(*intersection),
                              1. / (64. * std::cos(std::numbers::pi / 6.)), 2.e-10, "m^2");
    }
    const MetricCube junction{{4.e6, 0., 0.}, axes, .125};
    const auto contact = sampleMaterial(inventory, {}, junction);
    requireSimulationCondition(failures, contact && contact->shares.size() == 3 && contact->contacts.size() == 3,
                               "Both donor bands terminate at the same host interface");
    if (contact) {
        requireSimulationNear(failures, "One angular wall and half a cap", areaOf(*contact), 1.5 / 64., 1.e-9, "m^2");
    }
    // Interleaved arrival order, including a volume below the rounding
    // resolution of its neighbour. Each band has its own innermost layer.
    for (double fraction : {.5, 1.e-30}) {
        auto layered = stock();
        auto old = arriving(middle, 0, 37. * unit * fraction);
        old.portion.entryRadialIndex = 3;
        lower.portion.transportedVolumeCubicMeters = 37. * unit * (1. - fraction);
        requireSimulationCondition(failures,
                                   assignMaterial(layered, shell, std::array{portion(shell), old, upper, lower}),
                                   "Two lower arrivals straddle an upper arrival in storage");
        for (double tangent : {-.2, -.04}) {
            const auto ray = normalizeVector({1., tangent, 0.});
            const MetricCube probe{scaleVector(ray, 3.5e6), axes, .125};
            const auto sample = sampleMaterial(layered, {}, probe);
            const auto expected = tangent < -.1 || fraction < .5 ? 3u : 1u;
            requireSimulationCondition(
                failures,
                owns(layered, shell, probe.centerMeters, expected) && owns(layered, shell, scaleVector(ray, 5.e6), 2) &&
                    sample && sample->shares.size() == 1 &&
                    sample->shares[0].region.owners == std::vector{PortionAddress{shell, expected}},
                "Within-band order and the higher donor are independent of each other");
        }
    }
}

inline void checkTurnoverBands(int& failures) {
    constexpr VolumeAddress lowerDonor{0, {0, 1, 3}};
    constexpr VolumeAddress upperDonor{0, {0, 1, 4}};
    for (bool lowerPromoted : {false, true}) {
        auto inventory = stock();
        auto host = portion(lowerPromoted ? lowerDonor : upperDonor);
        host.portion.throughSide = 0;
        host.portion.entryRadialIndex = host.portion.origin.root[2];
        host.portion.donorRadialIndex = host.portion.entryRadialIndex;
        const double unit = volumeCubicMeters(*inventory.grid, shell) / 189.;
        const auto other = arriving(lowerPromoted ? upperDonor : lowerDonor, 0, (lowerPromoted ? 152. : 37.) * unit);
        requireSimulationCondition(failures, assignMaterial(inventory, shell, std::array{host, other}),
                                   "Promote either donor after complete turnover");
        const auto strata = materialStrata(materialAt(inventory, shell));
        requireSimulationCondition(failures, strata && strata->size() == 2 && !strata->back().ordinal,
                                   "The promoted portion remains the last host stratum");
        for (double tangent : {-.2, .2}) {
            const auto ray = normalizeVector({1., tangent, 0.});
            const auto seam = probeCube(*inventory.grid, ray, 2.e6, {.edgeMeters = .125, .pitchDegrees = 30.});
            const auto sample = sampleMaterial(inventory, {}, seam);
            requireSimulationCondition(failures,
                                       owns(inventory, shell, scaleVector(ray, 3.5e6), lowerPromoted ? 0 : 1) &&
                                           owns(inventory, shell, scaleVector(ray, 5.e6), lowerPromoted ? 1 : 0) &&
                                           sample && sample->shares.size() == 2 && sample->contacts.size() == 1,
                                       "Both donor intervals span the column from entry to exit after turnover");
            if (sample) {
                requireSimulationNear(failures, "Full turnover contact", areaOf(*sample),
                                      1. / (64. * std::cos(std::numbers::pi / 6.)), 2.e-10, "m^2");
            }
        }
    }

    auto inventory = stock();
    // The perpendicular inflow occupies the positive half of the second
    // tangent. In the remaining half the lower band has two equal portions.
    auto host = portion(lowerDonor);
    host.portion.throughSide = 0;
    host.portion.entryRadialIndex = lowerDonor.root[2];
    host.portion.donorRadialIndex = lowerDonor.root[2];
    const double unit = volumeCubicMeters(*inventory.grid, shell) / 378.;
    const auto incoming = std::array{host, arriving(upperDonor, 0, 152. * unit), arriving(lowerDonor, 0, 18.5 * unit),
                                     arriving(shell, 3, 189. * unit)};
    requireSimulationCondition(failures, assignMaterial(inventory, shell, incoming),
                               "A promoted donor shares its band with a newer arrival");
    for (double tangent : {-.1, .1}) {
        const auto remaining = normalizeVector({1., tangent, -.1});
        const auto crossing = normalizeVector({1., tangent, .1});
        requireSimulationCondition(
            failures,
            owns(inventory, shell, scaleVector(remaining, 3.5e6), tangent < 0. ? 2 : 0) &&
                owns(inventory, shell, scaleVector(remaining, 5.e6), 1) &&
                owns(inventory, shell, scaleVector(crossing, 5.e6), 3),
            "Other sides cut first and the promoted host lies behind later arrivals in its band");
    }
}
} // namespace derivean::simulation::test::strata
