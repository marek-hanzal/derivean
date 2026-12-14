#include "FieldEvidence.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include <map>

namespace derivean::engine::test::planetRestart {
FieldEvidence::FieldEvidence(const std::filesystem::path& path, bool record)
    : stream(path, std::ios::binary | (record ? std::ios::out | std::ios::trunc : std::ios::in)),
      boundary(path.filename().string()), recording(record) {
    require(stream.good(), "cannot open field evidence at " + boundary);
}

void FieldEvidence::finish() {
    if (recording) {
        stream.close();
        require(stream.good(), "cannot finish field evidence at " + boundary);
    } else {
        require(stream.peek() == std::char_traits<char>::eof() && stream.eof(),
                "unexpected extra field evidence at " + boundary);
    }
}

void FieldEvidence::difference(std::string_view name, std::string_view unit, std::string_view actual,
                               std::string_view expected) const {
    throw std::runtime_error(std::format("{} | region {} member {} | {} was {} {}, expected {} {}", boundary, region,
                                         member, name, actual, unit, expected, unit));
}

void FieldEvidence::vector(std::string_view name, std::string_view unit, world::Vector3Double value) {
    field(name, unit, value.coordinateX, ".X");
    field(name, unit, value.coordinateY, ".Y");
    field(name, unit, value.coordinateZ, ".Z");
}

void FieldEvidence::seconds(std::string_view name, const simulation::time::ExactSeconds& actual) {
    const auto text = actual.str();
    if (recording) {
        const auto size = text.size();
        stream.write(reinterpret_cast<const char*>(&size), sizeof(size));
        stream.write(text.data(), static_cast<std::streamsize>(text.size()));
    } else {
        std::size_t size = 0;
        stream.read(reinterpret_cast<char*>(&size), sizeof(size));
        require(stream.good() && size <= 4096, "invalid exact seconds evidence at " + boundary);
        std::string expected(size, '\0');
        stream.read(expected.data(), static_cast<std::streamsize>(expected.size()));
        require(stream.good(), "incomplete exact seconds evidence at " + boundary);
        if (text != expected) {
            difference(name, "s", text, expected);
        }
    }
}

void observeTime(FieldEvidence& evidence, const simulation::time::SampleTime& time) {
    const auto& [mode, step, stepCount, elapsedSeconds] = time;
    evidence.field("time.mode", "enum", static_cast<int>(mode));
    evidence.field("time.step", "steps", step);
    evidence.field("time.stepCount", "steps", stepCount);
    evidence.seconds("time.elapsedSeconds", elapsedSeconds);
}

void observeMatter(FieldEvidence& evidence, const world::MatterSnapshot& matter) {
    const auto& [fields, layout, entries] = matter;
    const auto& [revision, extents, componentOffsets, components, internalEnergy, momentumByPoint] = *fields;
    evidence.field("matter.revision", "revision", revision);
    evidence.vector("spatial.coverage.lower", "m", layout.coverage.lowerMeters);
    evidence.vector("spatial.coverage.upper", "m", layout.coverage.upperMeters);
    evidence.field("spatial.cellWidth", "m", layout.cellWidthMeters);
    evidence.field("spatial.maximumReferences", "entries", layout.maximumReferences);
    evidence.field("spatial.entries.size", "entries", entries.size());
    for (std::size_t entry = 0; entry < entries.size(); ++entry) {
        const auto& value = entries[entry];
        evidence.region = value.point;
        for (std::size_t axis = 0; axis < value.cell.size(); ++axis) {
            evidence.member = entry * value.cell.size() + axis;
            evidence.field("spatial.cell", "index", value.cell[axis]);
        }
        evidence.field("spatial.point", "index", value.point);
    }
    evidence.field("matter.extents.size", "regions", extents.size());
    evidence.field("matter.components.size", "entries", components.size());
    evidence.field("matter.componentOffsets.size", "entries", componentOffsets.size());
    evidence.field("matter.energy.size", "entries", internalEnergy.size());
    evidence.field("matter.momentum.size", "entries", momentumByPoint.size());
    require(componentOffsets.size() == extents.size() + 1 && internalEnergy.size() == extents.size() &&
                momentumByPoint.size() == extents.size(),
            "incomplete S01 evidence");
    std::map<std::uint32_t, world::CompensatedSum> componentTotals;
    world::CompensatedSum energyTotal;
    std::array<world::CompensatedSum, 3> momentumTotal;
    for (std::size_t region = 0; region < extents.size(); ++region) {
        evidence.region = region;
        const auto& extent = extents[region];
        for (std::size_t corner = 0; corner < extent.cornersMeters.size(); ++corner) {
            evidence.member = corner;
            evidence.vector("matter.corner", "m", extent.cornersMeters[corner]);
        }
        evidence.member = 0;
        evidence.field("matter.componentOffset", "index", componentOffsets[region]);
        for (const auto& component : world::pointComponents(*fields, region)) {
            evidence.field("matter.component", "key", component.component);
            evidence.field("matter.componentMass", "kg", component.kilograms);
            world::accumulate(componentTotals[component.component], component.kilograms);
            ++evidence.member;
        }
        evidence.member = 0;
        evidence.field("matter.internalEnergy", "J", internalEnergy[region]);
        world::accumulate(energyTotal, internalEnergy[region]);
        const auto momentum = momentumByPoint[region];
        evidence.vector("matter.momentum", "kg m/s", momentum);
        world::accumulate(momentumTotal[0], momentum.coordinateX);
        world::accumulate(momentumTotal[1], momentum.coordinateY);
        world::accumulate(momentumTotal[2], momentum.coordinateZ);
    }
    evidence.field("matter.finalComponentOffset", "index", componentOffsets.back());
    for (const auto& [component, amount] : componentTotals) {
        evidence.member = component;
        evidence.field("balance.componentMass", "kg", world::combined(amount));
    }
    evidence.member = 0;
    evidence.field("balance.internalEnergy", "J", world::combined(energyTotal));
    evidence.vector(
        "balance.momentum", "kg m/s",
        {world::combined(momentumTotal[0]), world::combined(momentumTotal[1]), world::combined(momentumTotal[2])});
}
} // namespace derivean::engine::test::planetRestart
