#pragma once
#include <boost/crc.hpp>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::engine::test::archiveFault {
inline void writeUnsigned(std::vector<std::byte>& bytes, std::size_t offset, std::uint64_t integer,
                          std::size_t length) {
    for (std::size_t index = 0; index < length; ++index) {
        bytes.at(offset + index) = static_cast<std::byte>((integer >> (8u * index)) & 0xFFu);
    }
}

inline void seal(std::vector<std::byte>& bytes) {
    const auto offset = bytes.size() - 4;
    boost::crc_32_type checksum;
    checksum.process_bytes(bytes.data(), offset);
    writeUnsigned(bytes, offset, checksum.checksum(), 4);
}
} // namespace derivean::engine::test::archiveFault
