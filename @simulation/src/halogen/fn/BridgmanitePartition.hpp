#pragma once

#include "halogen/schema/BridgmaniteMelt.hpp"
#include "halogen/schema/PartitionAmounts.hpp"
#include "halogen/schema/PartitionLaw.hpp"

#include <optional>

namespace derivean::simulation::halogen {

// Conditional dilute transfer from silicate melt to bridgmanite, on a common mass-fraction activity scale.
[[nodiscard]] std::optional<PartitionLaw> bridgmanitePartition(chemistry::Element element,
                                                               const BridgmaniteMelt& mixture) noexcept;

// Convert the dilute transfer standard for one atom per trace molecule in both phases.
[[nodiscard]] std::optional<double> moleFractionTransferGibbsJoulesPerMole(const PartitionLaw& law,
                                                                           double solidMeanKilogramsPerMole,
                                                                           double meltMeanKilogramsPerMole) noexcept;

// Distribute only the stock available to this pair. Both phase masses include their dissolved constituents.
[[nodiscard]] std::optional<PartitionAmounts> partitionHalogen(const PartitionLaw& law, double elementKilograms,
                                                               double bridgmaniteKilograms,
                                                               double silicateMeltKilograms) noexcept;

} // namespace derivean::simulation::halogen
