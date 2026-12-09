#pragma once

#include "crack-bridge-rupture/schema/CrackBridgeRupture.hpp"
#include "crack-bridge-tension/schema/CrackBridgeTension.hpp"
#include "crack-feed/schema/CrackFeed.hpp"
#include "free-surface-crack-fill/schema/FreeSurfaceCrackFill.hpp"
#include "thermal-load-transfer/schema/ThermalStripRestraint.hpp"

#include <optional>

namespace derivean::application::freeSurfaceCrackFeed {

[[nodiscard]] std::optional<simulation::crackFeed::CrackFeed> evaluateFreeSurfaceCrackFeed(
    const freeSurfaceCrackFill::FreeSurfaceCrackFill& trial, double ageSeconds) noexcept;

[[nodiscard]] std::optional<simulation::crackBridgeTension::CrackBridgeTension> evaluateFreeSurfaceCrackFeedProof(
    const freeSurfaceCrackFill::FreeSurfaceCrackFill& trial, const simulation::crackFeed::CrackFeed& feed) noexcept;

[[nodiscard]] std::optional<simulation::crackBridgeRupture::CrackBridgeRupture> evaluateFreeSurfaceCrackFeedRupture(
    const freeSurfaceCrackFill::FreeSurfaceCrackFill& trial, const simulation::crackFeed::CrackFeed& feed,
    const simulation::thermalLoadTransfer::ThermalStripRestraint& restraint) noexcept;

} // namespace derivean::application::freeSurfaceCrackFeed
