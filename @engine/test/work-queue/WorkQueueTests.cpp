#include "WorkQueueTests.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <cstdio>
#include <exception>
#include <format>
#include <limits>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <thread>
#include <vector>

namespace derivean::engine::test {
namespace {

void checkThreadCount() {
    const auto caller = std::this_thread::get_id();
    core::WorkQueue queue;
    queue.runBatch(8, [caller](std::size_t) {
        if (std::this_thread::get_id() != caller) {
            throw std::runtime_error("A default queue left the calling thread");
        }
    });
    try {
        core::WorkQueue invalid{0};
    } catch (const std::invalid_argument&) {
        return;
    }
    throw std::runtime_error("A queue accepted zero threads");
}

void checkIndexedResults(core::WorkQueue& queue, std::size_t count) {
    std::vector<std::atomic<unsigned>> visits(count);
    std::vector<std::size_t> results(count);
    queue.runBatch(count, [&, offset = std::make_unique<std::size_t>(7)](std::size_t index) {
        if (index >= count || visits[index].fetch_add(1) != 0) {
            throw std::runtime_error(std::format("Unexpected or duplicate index {} of {}", index, count));
        }
        results[index] = index + *offset;
    });
    for (std::size_t index = 0; index < count; ++index) {
        if (results[index] != index + 7) {
            throw std::runtime_error(
                std::format("Index {} of {} expected {}, got {}", index, count, index + 7, results[index]));
        }
    }
}

struct Failure final : std::exception {
    explicit Failure(std::size_t failedIndex) : index(failedIndex) {
    }

    std::size_t index;
};

// Require concurrent work without relying on sleep or on the order in which the caller and workers start.
void checkReverseCompletion(core::WorkQueue& queue, std::size_t count, bool fail) {
    std::mutex mutex;
    std::condition_variable changed;
    std::size_t remaining = count;
    std::vector<std::thread::id> threads(count);
    const auto evaluate = [&](std::size_t index) {
        std::unique_lock lock{mutex};
        if (!changed.wait_for(lock, std::chrono::seconds{5}, [&] {
                return remaining == index + 1;
            })) {
            throw std::runtime_error(std::format("Concurrent work stalled at index {} of {}", index, count));
        }
        threads.at(index) = std::this_thread::get_id();
        --remaining;
        changed.notify_all();
        if (fail && (index == count - 1 || index == 0)) {
            throw Failure{index};
        }
    };
    try {
        queue.runBatch(count, evaluate);
        if (fail) {
            throw std::runtime_error("Batch lost both exceptions");
        }
    } catch (const Failure& failure) {
        if (!fail || failure.index != 0) {
            throw std::runtime_error(std::format("Reverse completion expected failure at 0, got {}", failure.index));
        }
    }
    std::ranges::sort(threads);
    if (remaining != 0 || !std::ranges::binary_search(threads, std::this_thread::get_id()) ||
        std::ranges::adjacent_find(threads) != threads.end()) {
        throw std::runtime_error(
            std::format("Expected {} distinct threads including the caller and a full drain", count));
    }
}

// On two threads, indices 7 and 23 lie inside separate claims of 16. Force both throw orders.
void checkFailureInsideClaim(std::size_t first) {
    core::WorkQueue queue{2};
    std::mutex mutex;
    std::condition_variable changed;
    std::size_t arrived = 0;
    std::size_t thrown = 0;
    std::array<unsigned, 129> visits{};
    try {
        queue.runBatch(visits.size(), [&](std::size_t index) {
            ++visits.at(index);
            // When the high block throws first, keep the low block short of its own failing index.
            if (index == 5 && first == 23) {
                std::unique_lock lock{mutex};
                if (!changed.wait_for(lock, std::chrono::seconds{5}, [&] {
                        return thrown == 1;
                    })) {
                    throw std::runtime_error("Index 23 did not fail before index 7");
                }
            }
            if (index != 7 && index != 23) {
                return;
            }
            std::unique_lock lock{mutex};
            ++arrived;
            changed.notify_all();
            if (!changed.wait_for(lock, std::chrono::seconds{5}, [&] {
                    return (first == 23 || arrived == 2) && (index == first || thrown == 1);
                })) {
                throw std::runtime_error(std::format("Stalled while forcing index {} to fail first", first));
            }
            ++thrown;
            changed.notify_all();
            // The other throw can only proceed once unwinding releases the mutex.
            throw Failure{index};
        });
        throw std::runtime_error("Batch lost an exception within a claim");
    } catch (const Failure& failure) {
        if (failure.index != 7 || thrown != 2) {
            throw std::runtime_error(
                std::format("Index {} first, expected failure 7 of two, got {} of {}", first, failure.index, thrown));
        }
    }
    for (std::size_t index = 0; index < visits.size(); ++index) {
        const unsigned expected = index <= 7 || (index >= 16 && index <= 23) ? 1 : 0;
        if (visits[index] != expected) {
            throw std::runtime_error(
                std::format("Index {} first, expected {} visits at {}, got {}", first, expected, index, visits[index]));
        }
    }
    checkIndexedResults(queue, visits.size());
}

void checkCancellation(core::WorkQueue& queue, std::size_t threadCount) {
    std::atomic<std::size_t> calls{};
    try {
        queue.runBatch(std::numeric_limits<std::size_t>::max(), [&](std::size_t index) {
            ++calls;
            throw Failure{index};
        });
        throw std::runtime_error("Batch unexpectedly accepted a failed evaluation");
    } catch (const Failure& failure) {
        if (failure.index != 0 || calls.load() > threadCount) {
            throw std::runtime_error(std::format("Expected failure at 0 and at most {} calls, got {} and {}",
                                                 threadCount, failure.index, calls.load()));
        }
    }
}

void checkOverlap(core::WorkQueue& queue) {
    std::atomic<unsigned> rejected{};
    const auto submit = [&] {
        try {
            queue.runBatch(1, [](std::size_t) {
            });
        } catch (const std::logic_error&) {
            ++rejected;
        }
    };
    queue.runBatch(16, [&](std::size_t index) {
        submit();
        if (index == 0) {
            std::jthread concurrent{submit};
        }
    });
    if (rejected.load() != 17) {
        throw std::runtime_error(std::format("Expected 17 rejected submissions, got {}", rejected.load()));
    }
}

void checkRecovery(core::WorkQueue& queue) {
    constexpr std::size_t count = 257;
    for (std::size_t failingIndex : {0, 7, 126, 256}) {
        try {
            queue.runBatch(count, [failingIndex](std::size_t index) {
                if (index == failingIndex) {
                    throw Failure{index};
                }
            });
            throw std::runtime_error(std::format("Lost failure at {} of {}", failingIndex, count));
        } catch (const Failure& failure) {
            if (failure.index != failingIndex) {
                throw std::runtime_error(std::format("Expected failure at {}, got {}", failingIndex, failure.index));
            }
        }
        checkIndexedResults(queue, count);
    }
}

} // namespace

bool checkWorkQueue() try {
    checkThreadCount();
    checkFailureInsideClaim(7);
    checkFailureInsideClaim(23);
    for (std::size_t threadCount : {1, 2, 4}) {
        core::WorkQueue queue{threadCount};
        checkOverlap(queue);
        checkCancellation(queue, threadCount);
        for (std::size_t count : {0, 1, 2, 3, 4, 17, 256, 4097}) {
            checkIndexedResults(queue, count);
        }
        if (threadCount > 1) {
            checkReverseCompletion(queue, threadCount, false);
            checkReverseCompletion(queue, threadCount, true);
        }
        checkRecovery(queue);
    }
    std::puts("Work queue PASS (1, 2, 4 threads, indexed results, reverse completion, failure and reuse)");
    return true;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "Work queue FAIL: %s\n", failure.what());
    return false;
} catch (...) {
    std::fputs("Work queue FAIL: unexpected exception\n", stderr);
    return false;
}

} // namespace derivean::engine::test
