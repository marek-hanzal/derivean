#pragma once

#include <array>
#include <atomic>
#include <climits>
#include <condition_variable>
#include <cstdint>
#include <deque>
#include <functional>
#include <mutex>
#include <string>
#include <thread>
#include <vector>

namespace derivean::core {

enum class WorkerQos : uint8_t {
    Default = 0,
    Interactive, // Latency-critical simulation/physics/meshing (macOS USER_INITIATED / Windows NORMAL)
    Background,  // Throughput/periodic work suited for E-cores (macOS UTILITY / Windows BELOW_NORMAL)
};

// Native CPU pool for the expensive, pure parts of the simulation. Tasks never decide results by
// arrival order: every task writes only its own output, so the thread count cannot change a world.
class Workers {
public:
    explicit Workers(unsigned threads = 0, WorkerQos qos = WorkerQos::Default, const char* name = nullptr);
    ~Workers();
    Workers(const Workers&) = delete;
    Workers& operator=(const Workers&) = delete;

    // Join active workers before their owners go away. No external caller can still submit work.
    void stop();

    unsigned threads() const { return unsigned(threads_.size()); }

    // Higher priority runs first; equal priorities run in submission order.
    //
    // Priority also orders what waits for what. A task, and a thread that holds a Claim, waits only
    // for work of a higher priority, or for work of the same priority that an order of the
    // owner's own builds earlier (the owner states that order). A thread whose ceiling is C may
    // therefore run any queued task ranked above C while it waits. Whatever that task waits for
    // ranks above C as well, so the wait never closes through this thread's stack, where
    // everything it holds ranks at C or below.
    uint64_t submit(std::function<void()> task, int priority = 0);

    // Removes a queued task by its submission ticket. A claimed task keeps running.
    bool cancelQueued(uint64_t ticket);

    // Held by a thread while it builds something others may wait for, at that build's priority.
    // It raises the thread's ceiling to the highest priority it holds and puts the previous
    // ceiling back when it ends. A thread holding nothing has no ceiling (INT_MIN).
    class Claim {
    public:
        explicit Claim(int ceiling = INT_MAX);
        ~Claim();
        Claim(const Claim&) = delete;
        Claim& operator=(const Claim&) = delete;

    private:
        int previous_;
    };

    // The calling thread's ceiling.
    static int ceiling();

    // Returns `priority` if work of that priority ranks above the calling thread's ceiling, or,
    // with `ordered` set, for work whose waits within one priority follow an order of its own, at
    // least matches it. Otherwise it throws std::logic_error, in every build: the wait would break
    // the order above. That order within a priority is the caller's to keep; this does not see it.
    static int above(int priority, bool ordered = false);

    // Runs queued tasks on the calling thread until `done` holds. Only a task ranked above the
    // thread's ceiling is run; a thread whose pool is stopping only waits. Lets a waiter work for
    // the tasks it waits on without parking a pool thread. `done` is called with the pool's lock
    // held, so it may take locks of its own that are never held while calling into the pool;
    // whoever makes it true calls notify().
    void helpUntil(const std::function<bool()>& done);

    // Splits [0, count) into contiguous ranges; returns after every range has finished. The caller
    // works through the ranges itself and free pool threads join in; it runs no other queued task
    // meanwhile, so it may be called from inside a task. `body` must give the same result however
    // the ranges are cut. A part on another thread runs at `priority` and holds it as a Claim.
    // A body that waits for other work passes a priority below everything it waits for; at Leaf
    // a body must not wait at all. The caller's own wait for the parts breaks no order: it takes
    // every range nobody else has, so it only waits for ranges already running.
    static constexpr int Leaf = 1 << 20;   // a body that waits for nothing

    template<class Fn>
    void parallelFor(int count, Fn&& body, int grain = 1, int priority = Leaf) {
        auto invoker = +[](const void* ctx, int begin, int end) {
            (*static_cast<const std::remove_reference_t<Fn>*>(ctx))(begin, end);
        };
        parallelForRaw(count, &body, invoker, grain, priority);
    }

    // Reusable spin barrier for persistent-team algorithms (`runTeam`).
    class TeamBarrier {
    public:
        void sync(int teamSize);

    private:
        friend class Workers;
#if defined(__APPLE__) && defined(__aarch64__)
        static constexpr size_t BarrierPad = 128;
#else
        static constexpr size_t BarrierPad = 64;
#endif
        alignas(BarrierPad) std::atomic<int> arrived{0};
        alignas(BarrierPad) std::atomic<uint64_t> epoch{0};
        void reset() {
            arrived.store(0, std::memory_order_relaxed);
            epoch.store(0, std::memory_order_relaxed);
        }
    };

    // Runs `body(int tid, int teamSize, TeamBarrier& barrier)` once per participating thread
    // (tid = 0 on the caller, tid = 1..teamSize-1 on pool workers) with static thread identity
    // and sub-microsecond spin barriers across phases. Falls back to teamSize=1 if another team
    // is already active on this pool. `body` must be noexcept and reach the same barrier sequence
    // on every thread.
    template<class Fn>
    void runTeam(int maxThreads, Fn&& body, int priority = Leaf) {
        auto invoker = +[](const void* ctx, int tid, int teamSize, TeamBarrier& barrier) {
            (*static_cast<const std::remove_reference_t<Fn>*>(ctx))(tid, teamSize, barrier);
        };
        runTeamRaw(maxThreads, &body, invoker, priority);
    }

    // Applies thread QoS and optional name hints to the calling thread (e.g. coordinator thread).
    static void setCurrentThreadHints(WorkerQos qos, const char* name = nullptr);

    // Wakes helpers that poll a completion flag owned by the caller.
    void notify();

private:
    static constexpr int MaxParallelSlots = 16;
    static constexpr uint32_t TeamSlotBit = 1u << 31;
#if defined(__APPLE__) && defined(__aarch64__)
    static constexpr size_t WorkerCacheLine = 128;
#else
    static constexpr size_t WorkerCacheLine = 64;
#endif

    struct Entry {
        int priority;
        uint64_t order;
        std::function<void()> task;
    };

    // Separate hot atomics onto distinct hardware cache lines (128 B on Apple Silicon, 64 B elsewhere)
    // to eliminate false sharing across cores.
    // `header` packs (generation << 18) | (activeWorkers << 2) | (claimed << 1) | active so claiming,
    // worker refcounting, and retiring are 100% atomic and ABA-free without a caller drain spin.
    struct alignas(WorkerCacheLine) ParallelSlot {
        std::atomic<uint64_t> header{0};
        int parts{0};
        int count{0};
        int priority{Leaf};
        const void* body{nullptr};
        void (*invoke)(const void*, int, int){nullptr};
        alignas(WorkerCacheLine) std::atomic<int> nextPart{0};
        alignas(WorkerCacheLine) std::atomic<int> remainingParts{0};
        alignas(WorkerCacheLine) std::atomic<bool> callerWaiting{false};
    };

    struct alignas(WorkerCacheLine) TeamSlot {
        std::atomic<uint64_t> header{0};
        int maxThreads{1};
        int priority{Leaf};
        const void* body{nullptr};
        void (*invoke)(const void*, int, int, TeamBarrier&){nullptr};
        alignas(WorkerCacheLine) std::atomic<uint32_t> enroll{0};
        alignas(WorkerCacheLine) std::atomic<int> finished{0};
        TeamBarrier barrier{};
    };

    void parallelForRaw(int count, const void* body, void (*invoke)(const void*, int, int), int grain, int priority);
    void runTeamRaw(int maxThreads, const void* body, void (*invoke)(const void*, int, int, TeamBarrier&), int priority);
    bool tryWorkSlot(int ceiling);
    void runSlotParts(ParallelSlot& slot, int slotIndex, bool applyClaim);
    void wakeWorkers(int needed);
    bool runOne(std::unique_lock<std::mutex>& lock);
    void loop(unsigned workerIndex);

    WorkerQos qos_{WorkerQos::Default};
    std::string name_;
    std::vector<std::thread> threads_;
    std::deque<Entry> queue_;
    std::mutex mutex_;
    std::mutex stopMutex_;
    std::condition_variable wake_;
    uint64_t submitted_{};

    alignas(WorkerCacheLine) std::atomic<bool> stopping_{false};
    alignas(WorkerCacheLine) std::atomic<bool> hasQueued_{false};
    alignas(WorkerCacheLine) std::atomic<uint32_t> activeSlotsMask_{0};
    alignas(WorkerCacheLine) std::atomic<uint32_t> parkEpoch_{0};
    alignas(WorkerCacheLine) std::atomic<int> sleepingWorkers_{0};
    alignas(WorkerCacheLine) std::atomic<int> helpWaiters_{0};
    alignas(WorkerCacheLine) std::atomic<bool> teamBusy_{false};
    std::array<ParallelSlot, MaxParallelSlots> slots_{};
    TeamSlot team_{};
};

} // namespace derivean::core
