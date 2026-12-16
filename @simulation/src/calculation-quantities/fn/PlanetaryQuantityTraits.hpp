#pragma once

#include "calculation-graph/schema/Measurement.hpp"
#include "calculation-graph/schema/QuantityTraits.hpp"
#include "calculation-graph/schema/Transfer.hpp"
#include "calculation-quantities/constant/PlanetaryFieldKinds.hpp"
#include "calculation-quantities/schema/CalculationDecision.hpp"
#include "calculation-quantities/schema/ChangeLocation.hpp"
#include "interval/schema/IntervalPosition.hpp"
#include "interval/schema/LocalCoordinate.hpp"
#include "matter/schema/ComponentMass.hpp"
#include "physical-transfer/schema/TransferRequest.hpp"
#include "physical-transfer/schema/TransferSettlement.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <memory>
#include <stop_token>
#include <string_view>
#include <vector>

namespace derivean::world {
struct MaterialFields;
} // namespace derivean::world

namespace derivean::simulation::gravity {
struct GravityField;
struct GravityMechanics;
} // namespace derivean::simulation::gravity

namespace derivean::simulation::thermodynamics {
struct ComponentLaw;
struct ThermodynamicState;
} // namespace derivean::simulation::thermodynamics

namespace derivean::simulation::thermalEvolution {
struct ThermalEnergyLedger;
} // namespace derivean::simulation::thermalEvolution

namespace derivean::simulation::radialMechanics {
struct RadialMechanicsLedger;
} // namespace derivean::simulation::radialMechanics

namespace derivean::simulation::crustalTectonics {
struct PlanetaryMorphologyMemory;
struct TectonicsLedger;
struct TectonicSurfaceState;
} // namespace derivean::simulation::crustalTectonics

namespace derivean::simulation::crustalSurface {
struct CrustalSurfaceState;
} // namespace derivean::simulation::crustalSurface

namespace derivean::simulation::surfaceFlow {
struct SurfaceFlowLedger;
} // namespace derivean::simulation::surfaceFlow

namespace derivean::simulation::graph {
// Include CalculationContext.hpp when binding the physical clock. Other graphs need no clock arithmetic.
struct CalculationContext;
} // namespace derivean::simulation::graph

namespace derivean::core::graph {

template <> struct QuantityTraits<simulation::graph::Quantity> {
    using Quantity = simulation::graph::Quantity;
    using ShapeType = simulation::graph::Shape;

    template <Quantity quantity> static consteval auto measure() {
        if constexpr (quantity == Quantity::components) {
            return Measurement<std::vector<world::ComponentMass>, ShapeType>{"kg", ShapeType::mixture};
        } else if constexpr (quantity == Quantity::componentMass) {
            return Measurement<world::ComponentMass, ShapeType>{"kg", ShapeType::component};
        } else if constexpr (quantity == Quantity::internalEnergy) {
            return Measurement<double, ShapeType>{"J", ShapeType::scalar};
        } else if constexpr (quantity == Quantity::momentum) {
            return Measurement<Vector3Double, ShapeType>{"kg m/s", ShapeType::vector};
        } else if constexpr (quantity == Quantity::requestedMass) {
            return Measurement<double, ShapeType>{"kg", ShapeType::scalar};
        } else if constexpr (quantity == Quantity::localCoordinate) {
            return Measurement<simulation::interval::LocalCoordinate, ShapeType>{"1", ShapeType::coordinate};
        } else if constexpr (quantity == Quantity::intervalPosition) {
            return Measurement<simulation::interval::IntervalPosition, ShapeType>{"1", ShapeType::position};
        } else if constexpr (quantity == Quantity::change) {
            return Measurement<simulation::graph::ChangeLocation, ShapeType>{"1", ShapeType::location};
        } else if constexpr (quantity == Quantity::changes) {
            return Measurement<std::vector<simulation::graph::ChangeLocation>, ShapeType>{"1", ShapeType::locations};
        } else if constexpr (quantity == Quantity::context) {
            return Measurement<simulation::graph::CalculationContext, ShapeType>{"s", ShapeType::context};
        } else if constexpr (quantity == Quantity::decision) {
            return Measurement<simulation::graph::CalculationDecision, ShapeType>{"1", ShapeType::decision};
        } else if constexpr (quantity == Quantity::transferStocks) {
            return Measurement<std::vector<simulation::transfer::TransferStock>, ShapeType>{"kg, J, kg m/s",
                                                                                            ShapeType::stocks};
        } else if constexpr (quantity == Quantity::occupiedVolumes) {
            return Measurement<std::vector<double>, ShapeType>{"m^3", ShapeType::occupiedVolumes};
        } else if constexpr (quantity == Quantity::componentLaws) {
            return Measurement<std::vector<simulation::thermodynamics::ComponentLaw>, ShapeType>{
                "1", ShapeType::componentLaws};
        } else if constexpr (quantity == Quantity::thermodynamicStates) {
            using States = std::vector<simulation::thermodynamics::ThermodynamicState>;
            return Measurement<std::shared_ptr<const States>, ShapeType>{"Pa, K, kg/m^3, m^3, J, J/(kg K), kg",
                                                                         ShapeType::thermodynamicStates};
        } else if constexpr (quantity == Quantity::materialFields) {
            return Measurement<std::shared_ptr<const world::MaterialFields>, ShapeType>{"m, kg, J, kg m/s",
                                                                                        ShapeType::materialFields};
        } else if constexpr (quantity == Quantity::gravityField) {
            return Measurement<std::shared_ptr<const simulation::gravity::GravityField>, ShapeType>{
                "m, kg", ShapeType::gravityField};
        } else if constexpr (quantity == Quantity::gravityMechanics) {
            return Measurement<std::shared_ptr<const simulation::gravity::GravityMechanics>, ShapeType>{
                "m, m/s^2, N, N m, J", ShapeType::gravityMechanics};
        } else if constexpr (quantity == Quantity::thermalLedger) {
            return Measurement<std::shared_ptr<const simulation::thermalEvolution::ThermalEnergyLedger>, ShapeType>{
                "J", ShapeType::thermalLedger};
        } else if constexpr (quantity == Quantity::radialLedger) {
            return Measurement<std::shared_ptr<const simulation::radialMechanics::RadialMechanicsLedger>, ShapeType>{
                "J, kg, m", ShapeType::radialLedger};
        } else if constexpr (quantity == Quantity::tectonicsLedger) {
            return Measurement<std::shared_ptr<const simulation::crustalTectonics::TectonicsLedger>, ShapeType>{
                "J, W, kg, m", ShapeType::tectonicsLedger};
        } else if constexpr (quantity == Quantity::tectonicSurfaceState) {
            return Measurement<std::shared_ptr<const simulation::crustalTectonics::TectonicSurfaceState>, ShapeType>{
                "rad, 1/s, Pa, m/s, W/m^2", ShapeType::tectonicSurfaceState};
        } else if constexpr (quantity == Quantity::planetaryMorphologyMemory) {
            return Measurement<std::shared_ptr<const simulation::crustalTectonics::PlanetaryMorphologyMemory>,
                               ShapeType>{"m^3, m, K, rad, 1", ShapeType::planetaryMorphologyMemory};
        } else if constexpr (quantity == Quantity::crustalSurfaceState) {
            return Measurement<std::shared_ptr<const simulation::crustalSurface::CrustalSurfaceState>, ShapeType>{
                "m, m/s, 1/s, K, 1", ShapeType::crustalSurfaceState};
        } else if constexpr (quantity == Quantity::surfaceFlowLedger) {
            return Measurement<std::shared_ptr<const simulation::surfaceFlow::SurfaceFlowLedger>, ShapeType>{
                "m^3, kg, J", ShapeType::surfaceFlowLedger};
        } else if constexpr (quantity == Quantity::cancellation) {
            return Measurement<std::stop_token, ShapeType>{"1", ShapeType::cancellation};
        } else if constexpr (quantity == Quantity::settlement) {
            return Measurement<simulation::transfer::TransferSettlement, ShapeType>{"kg, J, kg m/s",
                                                                                    ShapeType::settlement};
        }
    }

    template <Quantity stockQuantity> struct RequestBinding {
        using ValueType = Transfer<world::ComponentMass>;
        static constexpr bool inheritStockUnit = false;
        static constexpr std::string_view unit = "kg";
        static constexpr Quantity quantity = Quantity::requestedMass;
        static constexpr ShapeType shape = ShapeType::transfer;
    };

    static consteval bool isStockQuantity(Quantity quantity) noexcept {
        return quantity == Quantity::components || quantity == Quantity::componentMass ||
               quantity == Quantity::transferStocks;
    }

    static consteval bool isTransferShape(ShapeType shape) noexcept {
        return shape == ShapeType::transfer;
    }

    static consteval bool isSettlementQuantity(Quantity quantity) noexcept {
        return quantity == Quantity::settlement;
    }

    static consteval bool supportsSettlement(Quantity quantity) noexcept {
        return quantity == Quantity::transferStocks;
    }

    static consteval bool requiresTransferShapeForProposal(Quantity quantity) noexcept {
        return quantity == Quantity::requestedMass;
    }

    static consteval bool isUnboundCoordinate(Quantity quantity) noexcept {
        return quantity == Quantity::localCoordinate;
    }

    static consteval bool requiresInterval(Quantity actual, Quantity expected) noexcept {
        return actual == Quantity::localCoordinate && (expected == Quantity::change || expected == Quantity::changes ||
                                                       expected == Quantity::intervalPosition);
    }

    static consteval bool isWakeQuantity(Quantity quantity) noexcept {
        return quantity == Quantity::change || quantity == Quantity::changes;
    }
};

template <>
struct QuantityTraits<simulation::graph::Quantity>::RequestBinding<simulation::graph::Quantity::transferStocks> {
    using ValueType = std::vector<simulation::transfer::TransferRequest>;
    static constexpr bool inheritStockUnit = true;
    static constexpr std::string_view unit{};
    static constexpr simulation::graph::Quantity quantity = simulation::graph::Quantity::transferRequests;
    static constexpr simulation::graph::Shape shape = simulation::graph::Shape::transfer;
};

} // namespace derivean::core::graph
