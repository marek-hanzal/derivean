#pragma once
#include "calculation-acceptance/Expect.hpp"
#include "sample-time/schema/SampleTime.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <array>
#include <bit>
#include <filesystem>
#include <fstream>

namespace derivean::engine::test::planetRestart {
// Local test evidence only. Scalar representations come directly from the running process.
// This assumes the two processes use the same binary and platform.
class FieldEvidence final {
  public:
    FieldEvidence(const std::filesystem::path& path, bool record);
    FieldEvidence(std::iostream& stream, std::string boundaryName, bool record);
    void finish();

    template <class Value>
        requires std::is_arithmetic_v<Value>
    void field(std::string_view name, std::string_view unit, Value actual, std::string_view coordinate = {}) {
        if (recording) {
            stream.write(reinterpret_cast<const char*>(&actual), sizeof(actual));
        } else {
            Value expected{};
            stream.read(reinterpret_cast<char*>(&expected), sizeof(expected));
            if (!stream) {
                difference(std::format("{}{}", name, coordinate), unit, std::format("{}", actual), "missing");
            }
            using Representation = std::array<std::byte, sizeof(Value)>;
            if (std::bit_cast<Representation>(actual) != std::bit_cast<Representation>(expected)) {
                difference(std::format("{}{}", name, coordinate), unit, std::format("{}", actual),
                           std::format("{}", expected));
            }
        }
    }

    void vector(std::string_view name, std::string_view unit, world::Vector3Double value);
    void seconds(std::string_view name, const simulation::time::ExactSeconds& actual);
    std::size_t region = 0;
    std::size_t member = 0;

  private:
    [[noreturn]] void difference(std::string_view name, std::string_view unit, std::string_view actual,
                                 std::string_view expected) const;

    std::fstream file;
    std::iostream& stream;
    std::string boundary;
    bool recording;
};

void observeTime(FieldEvidence& evidence, const simulation::time::SampleTime& time);
void observeMatter(FieldEvidence& evidence, const world::MatterSnapshot& matter);
} // namespace derivean::engine::test::planetRestart
