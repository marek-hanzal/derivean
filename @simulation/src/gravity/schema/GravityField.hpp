#pragma once
#include "matter/schema/MaterialFields.hpp"
#include <expected>
#include <memory>
#include <string>
#include <utility>

namespace derivean::simulation::gravity {
struct GravityField;
using GravityView = std::shared_ptr<const GravityField>;

// Retain the exact source object. Distinct candidates can have the same revision number.
struct GravityField {
    const std::shared_ptr<const world::MaterialFields> fields;
    const std::vector<double> massesKilograms;

  private:
    // Only the assembler can bind derived masses to a particular inventory.
    friend std::expected<GravityView, std::string> assembleGravityField(std::shared_ptr<const world::MaterialFields>);

    GravityField(std::shared_ptr<const world::MaterialFields> source, std::vector<double> masses)
        : fields(std::move(source)), massesKilograms(std::move(masses)) {
    }
};
} // namespace derivean::simulation::gravity
