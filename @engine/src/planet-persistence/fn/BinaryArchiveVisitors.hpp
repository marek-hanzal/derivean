#pragma once

#include "planet-persistence/fn/BinaryArchiveBuffer.hpp"

#include <cstddef>
#include <expected>
#include <string>
#include <vector>

namespace derivean::engine::planetPersistence::detail {

inline void ignoreExpected(const std::expected<void, std::string>& status) noexcept {
    static_cast<void>(status.has_value());
}

template <typename Visitor>
[[nodiscard]] inline std::expected<void, std::string> applyAllFields(Visitor&& visitor, auto&... fields) {
    std::expected<void, std::string> outcome{};
    (void)((outcome = visitor(fields), outcome.has_value()) && ...);
    return outcome;
}

struct WriteScalarVisitor {
    BinaryArchiveWriter& writer;

    template <typename Scalar> [[nodiscard]] std::expected<void, std::string> operator()(const Scalar& field) const {
        writer.writeScalar(field);
        return {};
    }
};

struct WriteBooleanVisitor {
    BinaryArchiveWriter& writer;

    [[nodiscard]] std::expected<void, std::string> operator()(bool field) const {
        writer.writeBoolean(field);
        return {};
    }
};

struct WriteVector3Visitor {
    BinaryArchiveWriter& writer;

    [[nodiscard]] std::expected<void, std::string> operator()(const core::Vector3Double& vector) const {
        writer.writeVector3Double(vector);
        return {};
    }
};

struct WriteNumericVectorVisitor {
    BinaryArchiveWriter& writer;

    template <typename Element>
    [[nodiscard]] std::expected<void, std::string> operator()(const std::vector<Element>& values) const {
        writer.writeNumericVector(values);
        return {};
    }
};

struct ReadScalarVisitor {
    BinaryArchiveReader& reader;

    template <typename Scalar> [[nodiscard]] std::expected<void, std::string> operator()(Scalar& field) const {
        return reader.readScalar(field);
    }
};

struct ReadBooleanVisitor {
    BinaryArchiveReader& reader;

    [[nodiscard]] std::expected<void, std::string> operator()(bool& field) const {
        return reader.readBoolean(field);
    }
};

struct ReadVector3Visitor {
    BinaryArchiveReader& reader;

    [[nodiscard]] std::expected<void, std::string> operator()(core::Vector3Double& vector) const {
        return reader.readVector3Double(vector);
    }
};

struct ReadNumericVectorVisitor {
    BinaryArchiveReader& reader;
    std::size_t expectedElementCount = 0U;

    template <typename Element>
    [[nodiscard]] std::expected<void, std::string> operator()(std::vector<Element>& values) const {
        return reader.readNumericVector(values, expectedElementCount);
    }
};

} // namespace derivean::engine::planetPersistence::detail
