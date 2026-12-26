// Coalescent simulation of founder haplotypes, called by simFounders in
// R/simFounders.R.
//
// The simulation runs backward in time from the sampled haplotypes. Recent
// history uses the exact coalescent with recombination of Hudson (1983), as
// formulated by Kelleher, Etheridge and McVean (2016) for their simulator
// msprime. The Ancestry class follows Algorithms H, R and C in S1 Text of that
// paper (https://doi.org/10.1371/journal.pcbi.1004842), which is published
// under the Creative Commons Attribution license, see LICENSE.note. Do not
// copy code from msprime itself, which is under the GPL.
//
// Before a given time the simulation uses the sequentially Markov coalescent
// SMC' of Marjoram and Wall (2006), under which two lineages can only coalesce
// when the stretches of chromosome they span overlap or touch. Without that
// rule, distant history has a great many coalescences between lineages that
// share nothing, and simulating them takes most of the time.
//
// A chromosome is divided into blocks and recombination only happens on the
// boundaries between them. Positions are therefore integers and the total
// recombination rate is held in integers, so it does not drift through
// rounding as events add to it and take from it. Blocks can stand for
// different physical and genetic lengths, which is how a recombination map is
// simulated.

#include <RcppArmadillo.h>

#include <algorithm>
#include <atomic>
#include <boost/random/poisson_distribution.hpp>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <iterator>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <thread>
#include <utility>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

#include "misc.h"
#include "rng.h"

namespace {

// Thrown to leave a simulation after the user interrupts it
struct Interrupted {};

// Lets the user interrupt a simulation that runs on several threads.
//
// Only the thread R runs on may call into R, so that thread looks for an
// interrupt and the others read what it found. Rcpp::checkUserInterrupt()
// raises a C++ exception rather than jumping out of the C++ code, so it can be
// caught here and does not leave the parallel region.
class InterruptChecker {
public:
  void check() {
    if (isMain() && !found) {
      poll();
    }
    if (found) {
      throw Interrupted();
    }
  }
  // Keeps the thread R runs on looking for an interrupt while other threads
  // are still working. It would otherwise wait for them without looking.
  void watch(const std::atomic<arma::uword> &nLeft) {
    while (isMain() && !found && nLeft > 0) {
      poll();
      std::this_thread::sleep_for(std::chrono::milliseconds(20));
    }
  }
  bool wasFound() const { return found; }

private:
  static bool isMain() {
#ifdef _OPENMP
    return omp_get_thread_num() == 0;
#else
    return true;
#endif
  }
  void poll() {
    try {
      Rcpp::checkUserInterrupt();
    } catch (Rcpp::internal::InterruptedException &) {
      found = true;
    }
  }

  std::atomic<bool> found{false};
};

// Samples from an exponential distribution with a rate of one. A uniform
// deviate can be zero but not one, so it is subtracted from one before taking
// the logarithm.
double sampleExp(alphasimrRng::rngEngine &rng) {
  return -std::log(1.0 - alphasimrRng::runif(rng));
}

// Samples an integer from 0 to n - 1
uint64_t sampleBelow(uint64_t n, alphasimrRng::rngEngine &rng) {
  uint64_t value = uint64_t(alphasimrRng::runif(rng) * double(n));
  return value < n ? value : n - 1;
}

// Binary indexed tree (Fenwick 1994) of the recombination rate each segment
// carries, used as in Kelleher et al. (2016). It
// gives the total, and finds the segment at a point along the running sum, in
// a time that grows with the logarithm of the number of segments. Items are
// numbered from one.
class RateTree {
public:
  RateTree() : capacity(1024), sum(0) {
    tree.assign(capacity + 1, 0);
    value.assign(capacity + 1, 0);
  }

  uint32_t size() const { return capacity; }
  uint64_t total() const { return sum; }

  void grow() {
    capacity *= 2;
    value.resize(std::size_t(capacity) + 1, 0);
    tree.assign(std::size_t(capacity) + 1, 0);
    for (uint32_t i = 1; i <= capacity; ++i) {
      tree[i] += value[i];
      uint32_t parent = i + (i & (~i + 1));
      if (parent <= capacity) {
        tree[parent] += tree[i];
      }
    }
  }

  void set(uint32_t item, uint64_t newValue) {
    // The difference wraps around when the value falls. Unsigned arithmetic
    // is defined to do so, and adding it still gives the right sums.
    uint64_t change = newValue - value[item];
    if (change == 0) {
      return;
    }
    value[item] = newValue;
    sum += change;
    for (uint32_t i = item; i <= capacity; i += i & (~i + 1)) {
      tree[i] += change;
    }
  }

  // Finds the item that holds point, which must be less than the total, and
  // how far into that item it falls
  uint32_t find(uint64_t point, uint64_t &remainder) const {
    uint32_t item = 0;
    for (uint32_t step = capacity; step > 0; step >>= 1) {
      if (item + step <= capacity && tree[item + step] <= point) {
        item += step;
        point -= tree[item];
      }
    }
    remainder = point;
    return item + 1;
  }

private:
  std::vector<uint64_t> tree;
  std::vector<uint64_t> value;
  uint32_t capacity; // Always a power of two
  uint64_t sum;
};

// The lineages during SMC', and the pairs of them that can coalesce.
//
// A lineage spans the chromosome from its first block to its last, whatever
// gaps it has in between, and two lineages can coalesce when their spans
// overlap or touch. The tree is a treap (Seidel and Aragon 1996) ordered by
// where spans start. Each lineage counts the earlier lineages whose spans
// reach it, so every pair that can coalesce is counted once, by the later of
// the two, and the counts add up to the number of pairs.
class SpanTree {
public:
  explicit SpanTree(alphasimrRng::rngEngine &rng) : rng(rng), nodes(1) {}

  bool empty() const { return root == 0; }
  uint64_t nPairs() const { return nodes[root].pairSum; }

  // Keeps a count of spans by where they end, so that inserting a lineage
  // need not list the spans that reach it. It takes memory for every block.
  void countEnds(uint32_t nBlocks) {
    endCount.assign(std::size_t(nBlocks) + 2, 0);
  }

  void insert(uint32_t start, uint32_t end, uint32_t id) {
    uint32_t before, reached, after;
    split(root, makeKey(start, id), before, after);
    split(after, makeKey(end, std::numeric_limits<uint32_t>::max()), reached,
          after);
    // The new span reaches every later lineage that starts by its end
    addToAll(reached, 1);
    int64_t nReaching;
    if (endCount.empty()) {
      found.clear();
      findReaching(before, start, std::numeric_limits<std::size_t>::max());
      nReaching = int64_t(found.size());
    } else {
      // Spans that end before this one starts must also start before it
      nReaching = int64_t(nodes[before].size) - countEndsBefore(start);
    }
    changeEnd(end, 1);

    uint32_t x;
    if (freeNodes.empty()) {
      x = uint32_t(nodes.size());
      nodes.push_back(Node());
    } else {
      x = freeNodes.back();
      freeNodes.pop_back();
      nodes[x] = Node();
    }
    nodes[x].start = start;
    nodes[x].end = end;
    nodes[x].id = id;
    nodes[x].priority = rng();
    nodes[x].pairs = nReaching;
    update(x);
    before = merge(before, x);
    reached = merge(reached, after);
    root = merge(before, reached);
  }

  // Removes a lineage and returns where its span ended
  uint32_t erase(uint32_t start, uint32_t id) {
    uint32_t before, x, reached, after;
    split(root, makeKey(start, id) - 1, before, after);
    split(after, makeKey(start, id), x, after);
    if (x == 0) {
      throw std::runtime_error("a lineage was lost, please report this error");
    }
    uint32_t end = nodes[x].end;
    changeEnd(end, -1);
    split(after, makeKey(end, std::numeric_limits<uint32_t>::max()), reached,
          after);
    addToAll(reached, -1);
    freeNodes.push_back(x);
    reached = merge(reached, after);
    root = merge(before, reached);
    return end;
  }

  // Samples one of the pairs that can coalesce, all equally likely
  void samplePair(uint32_t &first, uint32_t &second) {
    uint64_t point = sampleBelow(nPairs(), rng);
    uint32_t x = root;
    while (true) {
      pushDown(x);
      uint64_t left = nodes[nodes[x].left].pairSum;
      if (point < left) {
        x = nodes[x].left;
        continue;
      }
      point -= left;
      if (point < uint64_t(nodes[x].pairs)) {
        break;
      }
      point -= uint64_t(nodes[x].pairs);
      x = nodes[x].right;
    }
    first = nodes[x].id;
    // What is left of point says which of the spans reaching x to take
    uint32_t start = nodes[x].start;
    uint32_t before, after;
    split(root, makeKey(start, first) - 1, before, after);
    found.clear();
    findReaching(before, start, std::size_t(point) + 1);
    root = merge(before, after);
    second = nodes[found.at(std::size_t(point))].id;
  }

private:
  struct Node {
    uint32_t left = 0, right = 0;
    uint32_t start = 0, end = 0, id = 0;
    uint32_t maxEnd = 0; // Furthest end in the subtree
    uint32_t size = 0;   // Number of lineages in the subtree
    uint64_t priority = 0;
    int64_t pairs = 0;    // Earlier lineages whose spans reach this one
    int64_t pending = 0;  // Change to pairs not yet passed to the children
    uint64_t pairSum = 0; // Sum of pairs over the subtree
  };

  alphasimrRng::rngEngine &rng;
  std::vector<Node> nodes; // The first stands for an empty subtree
  std::vector<uint32_t> freeNodes;
  std::vector<uint32_t> found;
  std::vector<uint32_t> endCount; // Binary indexed tree, or empty if unused
  uint32_t root = 0;

  // Orders lineages by start, then by id so that no two are equal
  static uint64_t makeKey(uint32_t start, uint32_t id) {
    return (uint64_t(start) << 32) | id;
  }

  void changeEnd(uint32_t end, int change) {
    for (std::size_t i = std::size_t(end) + 1; i < endCount.size();
         i += i & (~i + 1)) {
      endCount[i] += uint32_t(change);
    }
  }

  int64_t countEndsBefore(uint32_t start) const {
    int64_t count = 0;
    for (std::size_t i = start; i > 0; i -= i & (~i + 1)) {
      count += endCount[i];
    }
    return count;
  }

  void addToAll(uint32_t x, int64_t change) {
    if (x != 0) {
      nodes[x].pairs += change;
      nodes[x].pending += change;
      nodes[x].pairSum += uint64_t(change) * nodes[x].size;
    }
  }

  void pushDown(uint32_t x) {
    if (nodes[x].pending != 0) {
      addToAll(nodes[x].left, nodes[x].pending);
      addToAll(nodes[x].right, nodes[x].pending);
      nodes[x].pending = 0;
    }
  }

  void update(uint32_t x) {
    Node &node = nodes[x];
    const Node &left = nodes[node.left];
    const Node &right = nodes[node.right];
    node.size = 1 + left.size + right.size;
    node.pairSum = uint64_t(node.pairs) + left.pairSum + right.pairSum;
    node.maxEnd = std::max(node.end, std::max(left.maxEnd, right.maxEnd));
  }

  // Splits a subtree into the lineages up to key and those after it
  void split(uint32_t x, uint64_t key, uint32_t &before, uint32_t &after) {
    if (x == 0) {
      before = 0;
      after = 0;
      return;
    }
    pushDown(x);
    uint32_t inner;
    if (makeKey(nodes[x].start, nodes[x].id) <= key) {
      uint32_t rest;
      split(nodes[x].right, key, inner, rest);
      nodes[x].right = inner;
      before = x;
      after = rest;
    } else {
      uint32_t rest;
      split(nodes[x].left, key, rest, inner);
      nodes[x].left = inner;
      before = rest;
      after = x;
    }
    update(x);
  }

  uint32_t merge(uint32_t x, uint32_t y) {
    if (x == 0) {
      return y;
    }
    if (y == 0) {
      return x;
    }
    if (nodes[x].priority > nodes[y].priority) {
      pushDown(x);
      uint32_t child = merge(nodes[x].right, y);
      nodes[x].right = child;
      update(x);
      return x;
    }
    pushDown(y);
    uint32_t child = merge(x, nodes[y].left);
    nodes[y].left = child;
    update(y);
    return y;
  }

  // Lists the lineages of a subtree whose spans reach start, stopping once
  // there are enough of them
  void findReaching(uint32_t x, uint32_t start, std::size_t enough) {
    if (x == 0 || nodes[x].maxEnd < start || found.size() >= enough) {
      return;
    }
    findReaching(nodes[x].left, start, enough);
    if (nodes[x].end >= start) {
      found.push_back(x);
    }
    findReaching(nodes[x].right, start, enough);
  }
};

// A period of history over which nothing changes, looking backward in time
struct Epoch {
  double start;       // Generations ago
  double size;        // Effective size, on the scale where a pair of lineages
                      // coalesces at a rate of 1/(2*size)
  double secondSize;  // The same for the second population, before it joins
  double relativeRec; // Recombination relative to the chromosome's rate
};

struct History {
  std::vector<Epoch> epochs;
  double splitTime;  // When the two populations join, or negative for one
  double switchTime; // When the exact coalescent gives way to SMC'
};

// What differs between chromosomes. The cumulative scales have a value for
// each block boundary, starting from zero, and are empty when all blocks are
// alike.
struct Chromosome {
  uint32_t nBlocks;
  double recRate; // Crossovers per meiosis per unit of recombination weight
  double mutRate; // Mutations per generation per unit of physical length
  std::size_t maxSites; // Zero keeps every site
  // Recombination weight of the boundaries inside the chromosome up to each
  // one. Without it each boundary has a weight of one.
  std::vector<uint64_t> recWeight;
  // Physical length up to each boundary. Without it each block has a length
  // of one.
  std::vector<double> length;
  // Length on the scale that kept sites are sampled uniformly on. Without it
  // that is the physical scale.
  std::vector<double> siteWeight;

  uint64_t recBefore(uint32_t boundary) const {
    return recWeight.empty() ? boundary : recWeight[boundary];
  }
};

// Reads a cumulative scale at a block boundary
double scaleAt(const std::vector<double> &scale, uint32_t boundary) {
  return scale.empty() ? double(boundary) : scale[boundary];
}

// Converts a point on a cumulative scale to a position in blocks
double toBlocks(const std::vector<double> &scale, double point,
                uint32_t nBlocks) {
  if (scale.empty()) {
    return point;
  }
  std::size_t next =
      std::upper_bound(scale.begin(), scale.end(), point) - scale.begin();
  if (next >= scale.size()) {
    return double(nBlocks);
  }
  double width = scale[next] - scale[next - 1];
  double part = width > 0.0 ? (point - scale[next - 1]) / width : 0.0;
  return double(next - 1) + part;
}

// Over the blocks from start to end, child descends from parent. An end is the
// boundary after the last block.
struct Edge {
  uint32_t start, end, parent, child;
};

// Simulates the ancestry of the sampled haplotypes on one chromosome.
//
// A lineage is a list of segments, the stretches of chromosome where it is
// ancestral to some of the sample and the rest of the sample has not yet
// found its common ancestor. Segments are held in one vector and refer to each
// other by index, with zero for none, and a lineage is known by its first
// segment. This representation, and the steps by which lineages split and
// join, are those of Kelleher et al. (2016). Populations, periods with sizes
// and recombination rates of their own, recombination maps and SMC' are
// additions to their listing.
class Ancestry {
public:
  Ancestry(const Chromosome &chromosome, const History &history,
           alphasimrRng::rngEngine &rng, InterruptChecker &interrupt)
      : chromosome(chromosome), history(history), rng(rng),
        interrupt(interrupt), segments(1), spans(rng) {}

  // The haplotypes are the first nodes, those of the first population first.
  // Later nodes are their common ancestors.
  std::vector<double> nodeTime;
  std::vector<Edge> edges;

  void run(uint32_t nFirst, uint32_t nSecond) {
    start(nFirst, nSecond);
    double time = 0;
    std::size_t epoch = 0;
    bool isSplit = nSecond > 0;
    // SMC' has no populations, so it waits until they have joined
    double switchTime =
        isSplit ? std::max(history.switchTime, history.splitTime)
                : history.switchTime;
    uint64_t nEvents = 0;

    while (isMarkov ? !spans.empty()
                    : !(lineages[0].empty() && lineages[1].empty())) {
      if (++nEvents % 4096 == 0) {
        interrupt.check();
      }
      if (!isMarkov && !isSplit && time >= switchTime) {
        switchToMarkov();
      }
      const Epoch &now = history.epochs[epoch];
      double nPairs = isMarkov ? double(spans.nPairs()) : countPairs(0);
      double firstRate = nPairs / (2.0 * now.size);
      double secondRate = countPairs(1) / (2.0 * now.secondSize);
      double recRate =
          chromosome.recRate * now.relativeRec * double(rates.total());
      double totalRate = firstRate + secondRate + recRate;

      // The rates hold until the next change in the history. Waiting times
      // are exponential, which have no memory, so one that passes the change
      // is thrown away and sampled again from the change.
      double nextChange = epoch + 1 < history.epochs.size()
                              ? history.epochs[epoch + 1].start
                              : std::numeric_limits<double>::infinity();
      bool isJoining = isSplit && history.splitTime <= nextChange;
      if (isJoining) {
        nextChange = history.splitTime;
      }
      bool isSwitching = !isMarkov && !isSplit && switchTime < nextChange;
      if (isSwitching) {
        nextChange = switchTime;
      }
      double nextEvent = totalRate > 0.0
                             ? time + sampleExp(rng) / totalRate
                             : std::numeric_limits<double>::infinity();
      if (nextEvent >= nextChange) {
        if (!std::isfinite(nextChange)) {
          throw std::runtime_error("the lineages never find a common ancestor");
        }
        time = nextChange;
        if (isSwitching) {
          continue;
        }
        if (isJoining) {
          joinPopulations();
          isSplit = false;
        } else {
          ++epoch;
        }
        continue;
      }

      time = nextEvent;
      double point = alphasimrRng::runif(rng) * totalRate;
      if (point < recRate) {
        recombine();
      } else if (point < recRate + firstRate || lineages[1].size() < 2) {
        coalesce(0, time);
      } else {
        coalesce(1, time);
      }
    }
  }

private:
  struct Segment {
    uint32_t start, end, node, previous, next;
    int population;
  };

  const Chromosome &chromosome;
  const History &history;
  alphasimrRng::rngEngine &rng;
  InterruptChecker &interrupt;

  std::vector<Segment> segments;
  std::vector<uint32_t> freeSegments;
  RateTree rates; // Recombination weight each segment carries
  // The lineages of each population, until SMC' takes over
  std::vector<uint32_t> lineages[2];
  SpanTree spans; // The lineages once it has
  bool isMarkov = false;
  // Number of lineages that are ancestral to the sample from each position to
  // the next one listed. It becomes zero where the whole sample has found its
  // common ancestor. The entry past the last block only marks the end. This is
  // the map S of Kelleher et al. (2016).
  std::map<uint32_t, int> depth;
  std::vector<Edge> newEdges;

  void start(uint32_t nFirst, uint32_t nSecond) {
    uint32_t nHap = nFirst + nSecond;
    nodeTime.assign(nHap, 0.0);
    for (uint32_t i = 0; i < nHap; ++i) {
      int population = i < nFirst ? 0 : 1;
      uint32_t segment = newSegment(0, chromosome.nBlocks, i, population);
      updateRate(segment);
      lineages[population].push_back(segment);
    }
    depth[0] = int(nHap);
    depth[chromosome.nBlocks] = -1;
  }

  double countPairs(int population) const {
    double n = double(lineages[population].size());
    return n * (n - 1.0) / 2.0;
  }

  void joinPopulations() {
    for (uint32_t head : lineages[1]) {
      lineages[0].push_back(head);
      for (uint32_t i = head; i != 0; i = segments[i].next) {
        segments[i].population = 0;
      }
    }
    lineages[1].clear();
  }

  void switchToMarkov() {
    isMarkov = true;
    // Eight megabytes at most. Longer chromosomes list the spans instead.
    if (chromosome.nBlocks <= 2000000) {
      spans.countEnds(chromosome.nBlocks);
    }
    for (uint32_t head : lineages[0]) {
      uint32_t last = head;
      while (segments[last].next != 0) {
        last = segments[last].next;
      }
      spans.insert(segments[head].start, segments[last].end, head);
    }
    lineages[0].clear();
  }

  uint32_t newSegment(uint32_t start, uint32_t end, uint32_t node,
                      int population) {
    uint32_t i;
    if (freeSegments.empty()) {
      i = uint32_t(segments.size());
      segments.push_back(Segment());
      if (i > rates.size()) {
        rates.grow();
      }
    } else {
      i = freeSegments.back();
      freeSegments.pop_back();
    }
    segments[i] = Segment{start, end, node, 0, 0, population};
    return i;
  }

  void freeSegment(uint32_t i) {
    rates.set(i, 0);
    freeSegments.push_back(i);
  }

  // A crossover matters when it separates two blocks of the same lineage. A
  // segment therefore carries the boundaries inside it and those of the gap
  // between it and the segment before it.
  void updateRate(uint32_t i) {
    const Segment &segment = segments[i];
    uint64_t from =
        segment.previous != 0
            ? chromosome.recBefore(segments[segment.previous].end - 1)
            : chromosome.recBefore(segment.start);
    rates.set(i, chromosome.recBefore(segment.end - 1) - from);
  }

  // Splits a lineage in two at a crossover. Follows Algorithm R of Kelleher et
  // al. (2016).
  void recombine() {
    uint64_t remainder;
    uint32_t cut = rates.find(sampleBelow(rates.total(), rng), remainder);
    uint64_t weight =
        chromosome.recBefore(segments[cut].end - 1) - remainder;
    uint32_t boundary = uint32_t(weight);
    if (!chromosome.recWeight.empty()) {
      boundary =
          uint32_t(std::lower_bound(chromosome.recWeight.begin(),
                                    chromosome.recWeight.end(), weight) -
                   chromosome.recWeight.begin());
    }

    int population = segments[cut].population;
    uint32_t head = 0;
    uint32_t oldEnd = 0;
    if (isMarkov) {
      head = cut;
      while (segments[head].previous != 0) {
        head = segments[head].previous;
      }
      oldEnd = spans.erase(segments[head].start, head);
    }

    uint32_t newHead; // First segment of the part after the crossover
    uint32_t newEnd;  // Where the part before it ends
    if (segments[cut].start < boundary) {
      // The crossover is inside the segment
      newHead =
          newSegment(boundary, segments[cut].end, segments[cut].node, population);
      uint32_t next = segments[cut].next;
      segments[newHead].next = next;
      if (next != 0) {
        segments[next].previous = newHead;
      }
      segments[cut].next = 0;
      segments[cut].end = boundary;
      updateRate(cut);
      newEnd = boundary;
    } else {
      // The crossover is in the gap before it
      uint32_t previous = segments[cut].previous;
      segments[previous].next = 0;
      segments[cut].previous = 0;
      newHead = cut;
      newEnd = segments[previous].end;
    }
    updateRate(newHead);

    if (isMarkov) {
      spans.insert(segments[head].start, newEnd, head);
      spans.insert(segments[newHead].start, oldEnd, newHead);
    } else {
      lineages[population].push_back(newHead);
    }
  }

  uint32_t takeRandomLineage(int population) {
    std::vector<uint32_t> &from = lineages[population];
    std::size_t i = std::size_t(sampleBelow(from.size(), rng));
    uint32_t head = from[i];
    from[i] = from.back();
    from.pop_back();
    return head;
  }

  // Gives depth an entry at a position, if it does not have one
  std::map<uint32_t, int>::iterator cutDepth(uint32_t position) {
    std::map<uint32_t, int>::iterator it = depth.lower_bound(position);
    if (it != depth.end() && it->first == position) {
      return it;
    }
    return depth.emplace_hint(it, position, std::prev(it)->second);
  }

  // Joins two lineages of a population into one. Where both are ancestral to
  // the sample they meet in a new node, and where only one is it carries on.
  // Follows Algorithm C of Kelleher et al. (2016).
  void coalesce(int population, double time) {
    uint32_t x, y;
    if (isMarkov) {
      spans.samplePair(x, y);
      spans.erase(segments[x].start, x);
      spans.erase(segments[y].start, y);
    } else {
      x = takeRandomLineage(population);
      y = takeRandomLineage(population);
    }

    uint32_t head = 0; // First segment of the joined lineage
    uint32_t last = 0; // Last segment added to it
    bool hasNode = false;
    uint32_t node = 0;
    uint32_t metFrom = 0; // Range over which the lineages met
    uint32_t metTo = 0;
    newEdges.clear();

    while (x != 0 || y != 0) {
      uint32_t add = 0; // Next segment of the joined lineage, if there is one
      if (x == 0 || y == 0) {
        // Only one is left, so the rest of it is added whole
        add = x != 0 ? x : y;
        x = 0;
        y = 0;
      } else {
        if (segments[y].start < segments[x].start) {
          std::swap(x, y);
        }
        if (segments[x].end <= segments[y].start) {
          add = x;
          x = segments[x].next;
          segments[add].next = 0;
        } else if (segments[x].start != segments[y].start) {
          uint32_t start = segments[y].start;
          add = newSegment(segments[x].start, start, segments[x].node,
                           population);
          segments[x].start = start;
        } else {
          uint32_t start = segments[x].start;
          uint32_t end = std::min(segments[x].end, segments[y].end);
          if (!hasNode) {
            hasNode = true;
            node = uint32_t(nodeTime.size());
            nodeTime.push_back(time);
            metFrom = start;
          }
          std::map<uint32_t, int>::iterator it = cutDepth(start);
          cutDepth(end);
          uint32_t reached;
          if (it->second == 2) {
            // These are the last two lineages here, so the sample has found
            // its common ancestor and nothing more is followed
            it->second = 0;
            reached = std::next(it)->first;
          } else {
            reached = start;
            while (it->second != 2 && reached < end) {
              --it->second;
              ++it;
              reached = it->first;
            }
            add = newSegment(start, reached, node, population);
          }
          metTo = reached;
          newEdges.push_back(Edge{start, reached, node, segments[x].node});
          newEdges.push_back(Edge{start, reached, node, segments[y].node});
          x = dropUpTo(x, reached);
          y = dropUpTo(y, reached);
        }
      }

      if (add == 0) {
        continue;
      }
      if (last == 0) {
        segments[add].previous = 0;
        head = add;
        last = add;
      } else if (segments[last].end == segments[add].start &&
                 segments[last].node == segments[add].node) {
        // The new segment carries straight on from the last one
        uint32_t next = segments[add].next;
        segments[last].end = segments[add].end;
        segments[last].next = next;
        if (next != 0) {
          segments[next].previous = last;
        }
        freeSegment(add);
      } else {
        segments[last].next = add;
        segments[add].previous = last;
        last = add;
      }
      updateRate(last);
    }

    if (head != 0) {
      if (isMarkov) {
        while (segments[last].next != 0) {
          last = segments[last].next;
        }
        spans.insert(segments[head].start, segments[last].end, head);
      } else {
        lineages[population].push_back(head);
      }
    }
    if (hasNode) {
      mergeDepth(metFrom, metTo);
      saveEdges();
    }
  }

  // Removes the part of a lineage's first segment that lies before end, and
  // returns the segment the lineage now starts with
  uint32_t dropUpTo(uint32_t i, uint32_t end) {
    if (segments[i].end == end) {
      uint32_t next = segments[i].next;
      freeSegment(i);
      return next;
    }
    segments[i].start = end;
    return i;
  }

  // Merges neighboring entries of depth that a coalescence has made equal
  void mergeDepth(uint32_t from, uint32_t to) {
    std::map<uint32_t, int>::iterator it = depth.lower_bound(from);
    if (it != depth.begin()) {
      --it;
    }
    while (true) {
      std::map<uint32_t, int>::iterator next = std::next(it);
      if (next == depth.end() || next->first > to) {
        break;
      }
      if (next->second == it->second) {
        depth.erase(next);
      } else {
        it = next;
      }
    }
  }

  // Stores the edges of a new node, with adjoining edges to the same child
  // merged into one
  void saveEdges() {
    std::sort(newEdges.begin(), newEdges.end(),
              [](const Edge &a, const Edge &b) {
                return a.child != b.child ? a.child < b.child
                                          : a.start < b.start;
              });
    Edge current = newEdges[0];
    for (std::size_t i = 1; i < newEdges.size(); ++i) {
      if (newEdges[i].child == current.child &&
          newEdges[i].start == current.end) {
        current.end = newEdges[i].end;
      } else {
        edges.push_back(current);
        current = newEdges[i];
      }
    }
    edges.push_back(current);
  }
};

// The sites of one chromosome
struct Sites {
  std::vector<double> position;      // Share of the blocks before each site
  std::vector<unsigned char> geno;   // Packed as in a MapPop
  double nMutations = 0;             // Including those that were not kept
  double maxWeight = 1;              // Chance of being kept where the weight is
                                     // largest, relative to the average
  std::string error;
};

// Samples the mutations on a genealogy and records which haplotypes carry
// each of the kept ones.
//
// Each mutation makes a new site. Given the genealogy, mutations are
// independent, so sampling only as many as are kept gives the same result as
// sampling all of them and then keeping a random subset.
void sampleSites(const Ancestry &ancestry, const Chromosome &chromosome,
                 uint32_t nHap, uint32_t nCopies,
                 alphasimrRng::rngEngine &rng, InterruptChecker &interrupt,
                 Sites &sites) {
  const std::vector<Edge> &edges = ancestry.edges;
  const std::vector<double> &nodeTime = ancestry.nodeTime;

  // Running sum over edges of their length in time times their length on a
  // scale along the chromosome
  std::vector<double> area(edges.size());
  auto sumAreas = [&](const std::vector<double> &scale) {
    double total = 0;
    for (std::size_t i = 0; i < edges.size(); ++i) {
      const Edge &edge = edges[i];
      total += (scaleAt(scale, edge.end) - scaleAt(scale, edge.start)) *
               (nodeTime[edge.parent] - nodeTime[edge.child]);
      area[i] = total;
    }
    return total;
  };

  double totalArea = sumAreas(chromosome.length);
  double expected = chromosome.mutRate * totalArea;
  if (!(expected < 1e9)) {
    throw std::runtime_error("the model gives over a billion segregating "
                             "sites on a chromosome");
  }
  std::size_t nSites = 0;
  if (expected > 0.0) {
    boost::random::poisson_distribution<int64_t, double> poisson(expected);
    nSites = std::size_t(poisson(rng));
  }
  sites.nMutations = double(nSites);
  bool isLimited = chromosome.maxSites > 0 && nSites > chromosome.maxSites;
  if (isLimited) {
    nSites = chromosome.maxSites;
  }

  // The number of mutations always depends on physical length. The weights
  // only change which of them are kept, so they do nothing when all are.
  bool isWeighted = isLimited && !chromosome.siteWeight.empty();
  const std::vector<double> &scale =
      isWeighted ? chromosome.siteWeight : chromosome.length;
  if (isWeighted) {
    // The largest weight is one, so without the genealogies this would be the
    // inverse of the mean weight. Genealogies differ in length along the
    // chromosome, and that changes how many mutations each part has to keep.
    double physicalArea = totalArea / double(chromosome.nBlocks);
    totalArea = sumAreas(scale);
    sites.maxWeight = physicalArea / totalArea;
  }

  // Sorting the points along the running sum finds all of their edges in one
  // pass
  std::vector<double> points(nSites);
  for (double &point : points) {
    point = alphasimrRng::runif(rng) * totalArea;
  }
  std::sort(points.begin(), points.end());
  // Position in blocks of each mutation, and the node below it
  std::vector<std::pair<double, uint32_t> > mutations(nSites);
  std::size_t e = 0;
  for (std::size_t i = 0; i < nSites; ++i) {
    while (e + 1 < edges.size() && area[e] <= points[i]) {
      ++e;
    }
    double from = scaleAt(scale, edges[e].start);
    double to = scaleAt(scale, edges[e].end);
    double point = from + alphasimrRng::runif(rng) * (to - from);
    mutations[i] = std::make_pair(toBlocks(scale, point, chromosome.nBlocks),
                                  edges[e].child);
  }
  std::vector<double>().swap(points);
  std::vector<double>().swap(area);
  std::sort(mutations.begin(), mutations.end());
  sites.position.resize(nSites);
  for (std::size_t i = 0; i < nSites; ++i) {
    sites.position[i] = mutations[i].first / double(chromosome.nBlocks);
  }

  // Rewrites edges in terms of the sites they cover, and drops those that
  // cover none. starts and ends hold, for each site, where its list of edges
  // that start or end there begins.
  auto firstSiteFrom = [&](uint32_t boundary) {
    return uint32_t(std::lower_bound(mutations.begin(), mutations.end(),
                                     std::make_pair(double(boundary),
                                                    uint32_t(0))) -
                    mutations.begin());
  };
  std::vector<Edge> kept;
  std::vector<std::size_t> starts(nSites + 2, 0), ends(nSites + 2, 0);
  for (const Edge &edge : edges) {
    uint32_t start = firstSiteFrom(edge.start);
    uint32_t end = firstSiteFrom(edge.end);
    if (start < end) {
      kept.push_back(Edge{start, end, edge.parent, edge.child});
      ++starts[start + 1];
      ++ends[end + 1];
    }
  }
  for (std::size_t i = 1; i < starts.size(); ++i) {
    starts[i] += starts[i - 1];
    ends[i] += ends[i - 1];
  }
  std::vector<std::size_t> byStart(kept.size()), byEnd(kept.size());
  {
    std::vector<std::size_t> nextStart = starts, nextEnd = ends;
    for (std::size_t i = 0; i < kept.size(); ++i) {
      byStart[nextStart[kept[i].start]++] = i;
      byEnd[nextEnd[kept[i].end]++] = i;
    }
  }

  // Walks along the sites, keeping the genealogy at the current one as a list
  // of children for each node, and follows each mutation down to the
  // haplotypes that carry it. Moving between genealogies by removing the edges
  // that end and adding those that start is Algorithm T of Kelleher et al.
  // (2016).
  const uint32_t none = std::numeric_limits<uint32_t>::max();
  std::vector<uint32_t> firstChild(nodeTime.size(), none);
  std::vector<uint32_t> nextSibling(nodeTime.size(), none);
  std::vector<uint32_t> previousSibling(nodeTime.size(), none);
  std::vector<uint32_t> toVisit;
  std::size_t nBins = (nSites + 7) / 8;
  sites.geno.assign(nBins * nHap * nCopies, 0);
  for (std::size_t site = 0; site < nSites; ++site) {
    if (site % 256 == 0) {
      interrupt.check();
    }
    for (std::size_t i = ends[site]; i < ends[site + 1]; ++i) {
      const Edge &edge = kept[byEnd[i]];
      uint32_t previous = previousSibling[edge.child];
      uint32_t next = nextSibling[edge.child];
      if (previous == none) {
        firstChild[edge.parent] = next;
      } else {
        nextSibling[previous] = next;
      }
      if (next != none) {
        previousSibling[next] = previous;
      }
    }
    for (std::size_t i = starts[site]; i < starts[site + 1]; ++i) {
      const Edge &edge = kept[byStart[i]];
      uint32_t next = firstChild[edge.parent];
      previousSibling[edge.child] = none;
      nextSibling[edge.child] = next;
      if (next != none) {
        previousSibling[next] = edge.child;
      }
      firstChild[edge.parent] = edge.child;
    }

    unsigned char bit = (unsigned char)(1U << (site % 8));
    toVisit.push_back(mutations[site].second);
    while (!toVisit.empty()) {
      uint32_t node = toVisit.back();
      toVisit.pop_back();
      if (node < nHap) {
        for (uint32_t copy = 0; copy < nCopies; ++copy) {
          std::size_t column = std::size_t(node) * nCopies + copy;
          sites.geno[nBins * column + site / 8] |= bit;
        }
      } else {
        for (uint32_t child = firstChild[node]; child != none;
             child = nextSibling[child]) {
          toVisit.push_back(child);
        }
      }
    }
  }
}

// Reads one chromosome's settings, which simFounders has checked, and checks
// what would otherwise lead to reading outside a vector
Chromosome readChromosome(const Rcpp::List &input) {
  Chromosome output;
  double nBlocks = Rcpp::as<double>(input["nBlocks"]);
  if (!(nBlocks >= 1.0 && nBlocks <= 2147483647.0)) {
    Rcpp::stop("nBlocks must be from 1 to 2^31-1");
  }
  output.nBlocks = uint32_t(nBlocks);
  output.recRate = Rcpp::as<double>(input["recRate"]);
  output.mutRate = Rcpp::as<double>(input["mutRate"]);
  double maxSites = Rcpp::as<double>(input["maxSites"]);
  if (!(maxSites >= 0.0 && maxSites <= 2147483647.0)) {
    Rcpp::stop("maxSites must be from 0 to 2^31-1");
  }
  output.maxSites = std::size_t(maxSites);
  std::vector<double> recWeight =
      Rcpp::as<std::vector<double> >(input["recWeight"]);
  output.length = Rcpp::as<std::vector<double> >(input["length"]);
  output.siteWeight = Rcpp::as<std::vector<double> >(input["siteWeight"]);
  for (const std::vector<double> *scale :
       {&recWeight, &output.length, &output.siteWeight}) {
    if (scale->empty()) {
      continue;
    }
    if (scale->size() != std::size_t(output.nBlocks) + 1) {
      Rcpp::stop("a scale must have a value for each block boundary");
    }
    if (scale->front() != 0.0 || !(scale->back() <= 1e15) ||
        !std::is_sorted(scale->begin(), scale->end())) {
      Rcpp::stop("a scale must start at zero and not decrease");
    }
  }
  output.recWeight.assign(recWeight.begin(), recWeight.end());
  return output;
}

} // namespace

// Simulates founder haplotypes for simFounders.
//
// chromosomes, one list of settings for each chromosome, see readChromosome
// nHap, number of haplotypes to simulate
// nSecond, how many of them, the last ones, are from the second population
// nCopies, copies of each haplotype in the output
// ploidy, chromosome copies of an individual
// epochStart, epochSize, epochSecondSize, epochRec, the fields of Epoch
// splitTime, generations ago that the populations join, negative for one
// switchTime, generations ago that the exact coalescent gives way to SMC'
// nThreads, number of threads
//
// Returns the packed genotypes, the positions of the sites as shares of the
// blocks, the number of mutations before limiting how many are kept, and how
// much more likely than average a mutation is to be kept where the weight is
// largest.
// [[Rcpp::export]]
Rcpp::List simCoalescent(Rcpp::List chromosomes, int nHap, int nSecond,
                         int nCopies, int ploidy,
                         std::vector<double> epochStart,
                         std::vector<double> epochSize,
                         std::vector<double> epochSecondSize,
                         std::vector<double> epochRec, double splitTime,
                         double switchTime, int nThreads) {
  if (nHap < 2 || nSecond < 0 || nSecond >= nHap || nCopies < 1 ||
      ploidy < 1 || nThreads < 1) {
    Rcpp::stop("invalid number of haplotypes, copies or threads");
  }
  if ((double(nHap) * nCopies) / ploidy > 2147483647.0 ||
      (int64_t(nHap) * nCopies) % ploidy != 0) {
    Rcpp::stop("the haplotypes do not make up whole individuals");
  }
  if (nSecond > 0 && !(splitTime >= 0.0)) {
    Rcpp::stop("two populations need a time to join");
  }
  std::size_t nEpochs = epochStart.size();
  if (nEpochs == 0 || epochSize.size() != nEpochs ||
      epochSecondSize.size() != nEpochs || epochRec.size() != nEpochs) {
    Rcpp::stop("every epoch needs a start, two sizes and a recombination rate");
  }

  History history;
  history.splitTime = splitTime;
  history.switchTime = switchTime;
  for (std::size_t i = 0; i < nEpochs; ++i) {
    history.epochs.push_back(Epoch{epochStart[i], epochSize[i],
                                   epochSecondSize[i], epochRec[i]});
  }
  arma::uword nChr = chromosomes.size();
  std::vector<Chromosome> settings;
  settings.reserve(nChr);
  for (arma::uword chr = 0; chr < nChr; ++chr) {
    settings.push_back(readChromosome(chromosomes[chr]));
  }

  // Each chromosome has a random number stream of its own, so results do not
  // depend on the number of threads. Each stream is one jump on from the last,
  // see cloneStream in rng.cpp.
  std::vector<alphasimrRng::rngPtr> rngs;
  rngs.reserve(nChr);
  dqrng::rng64_t baseRng = alphasimrRng::createRng();
  for (arma::uword chr = 0; chr < nChr; ++chr) {
    rngs.push_back(chr == 0 ? baseRng->clone(1) : rngs[chr - 1]->clone(1));
  }

  std::vector<Sites> sites(nChr);
  InterruptChecker interrupt;
  std::atomic<arma::uword> nLeft(nChr);
#ifdef _OPENMP
#pragma omp parallel num_threads(nThreads)
#endif
  {
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1) nowait
#endif
    for (arma::uword chr = 0; chr < nChr; ++chr) {
      // An exception must not leave the parallel region, so errors are stored
      // and raised after it
      try {
        Ancestry ancestry(settings[chr], history, *rngs[chr], interrupt);
        ancestry.run(uint32_t(nHap - nSecond), uint32_t(nSecond));
        sampleSites(ancestry, settings[chr], uint32_t(nHap), uint32_t(nCopies),
                    *rngs[chr], interrupt, sites[chr]);
      } catch (const Interrupted &) {
        // Reported below
      } catch (const std::bad_alloc &) {
        sites[chr].error = "not enough memory for a simulation this large";
      } catch (const std::exception &error) {
        sites[chr].error = error.what();
      }
      --nLeft;
    }
    interrupt.watch(nLeft);
  }
  if (interrupt.wasFound()) {
    throw Rcpp::internal::InterruptedException();
  }
  for (arma::uword chr = 0; chr < nChr; ++chr) {
    if (!sites[chr].error.empty()) {
      Rcpp::stop(sites[chr].error);
    }
  }

  arma::uword nInd = arma::uword(nHap) * nCopies / ploidy;
  Rcpp::List geno(nChr), position(nChr);
  Rcpp::NumericVector nMutations(nChr), maxWeight(nChr);
  for (arma::uword chr = 0; chr < nChr; ++chr) {
    Rcpp::RawVector chrGeno =
        newChrGeno((sites[chr].position.size() + 7) / 8, ploidy, nInd);
    std::copy(sites[chr].geno.begin(), sites[chr].geno.end(), chrGeno.begin());
    // Freed as they are copied, so that no more than one chromosome is held
    // twice
    std::vector<unsigned char>().swap(sites[chr].geno);
    geno[chr] = chrGeno;
    position[chr] = sites[chr].position;
    nMutations[chr] = sites[chr].nMutations;
    maxWeight[chr] = sites[chr].maxWeight;
  }
  return Rcpp::List::create(Rcpp::Named("geno") = geno,
                            Rcpp::Named("position") = position,
                            Rcpp::Named("nMutations") = nMutations,
                            Rcpp::Named("maxWeight") = maxWeight);
}
