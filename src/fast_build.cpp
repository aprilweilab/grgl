/* Genotype Representation Graph Library (GRGL)
 * Copyright (C) 2025 April Wei
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * with this program.  If not, see <https://www.gnu.org/licenses/>.
 */
#include "fast_build.h"

#include <array>
#include <cassert>
#include <chrono>
#include <deque>
#include <limits>
#include <stdexcept>
#include <unordered_map>

#include "grg_helpers.h"
#include "grgl/common.h"
#include "grgl/grg.h"
#include "grgl/grgnode.h"
#include "grgl/mut_iterator.h"
#include "grgl/mutation.h"
#include "grgl/windowing.h"
#include "util.h"

#include "hap_segment.h"

#ifdef DEBUG_SANITY_CHECKS
#include "grgl/visitor.h"

#define DEBUG_PRINT(msg) std::cout << msg
#else
#define DEBUG_PRINT(msg)
#endif

namespace grgl {

inline bool hasBSFlag(GrgBuildFlags flags, GrgBuildFlags flag) { return (bool)(flags & flag); }

// NOTE: sampleToPop can be either individual indices or individual IDs. The build flags determine which
// to look for, or individual indices are used if the GRG has no individual IDs.
void addExtraInfoToGRG(MutableGRGPtr& grg,
                       grgl::MutationIterator& mutationIterator,
                       GrgBuildFlags buildFlags,
                       const std::map<std::string, std::string>& sampleToPop,
                       const std::vector<std::string>& orderedPops) {
#define GRGBS_LOG_OUTPUT(msg)                                                                                          \
    do {                                                                                                               \
        if (static_cast<bool>(buildFlags & GBF_VERBOSE_OUTPUT)) {                                                      \
            std::cerr << msg;                                                                                          \
        }                                                                                                              \
    } while (0)

    // If the ordered populations were provided, add them first so we're gauranteed to get the
    // same order in the GRG.
    std::map<std::string, size_t> popDescriptionMap;
    if (!orderedPops.empty()) {
        for (size_t i = 0; i < orderedPops.size(); i++) {
            auto insertPair = popDescriptionMap.emplace(orderedPops[i], i);
            api_exc_check(insertPair.second, "Duplicate population description provided");
            grg->addPopulation(orderedPops[i]);
        }
    }

    // Population mapping.
    std::vector<std::string> indivIds;
    if (!sampleToPop.empty()) {
        // Get the numeric ID for the population description
        auto getPopId = [&](const std::string& popDescription) {
            const size_t nextPopId = popDescriptionMap.size();
            const auto& findPopIt = popDescriptionMap.emplace(popDescription, nextPopId);
            const auto popId = findPopIt.first->second;
            if (findPopIt.second) {
                release_assert(popId == nextPopId);
                grg->addPopulation(popDescription);
            } else {
                release_assert(popId != nextPopId);
            }
            return popId;
        };

        size_t ploidy = 0;
        size_t numIndividuals = 0;
        bool isPhased = false;
        mutationIterator.getMetadata(ploidy, numIndividuals, isPhased);
        indivIds = mutationIterator.getIndividualIds();
        api_exc_check(sampleToPop.size() == numIndividuals,
                      "You must specify a population for every individual (either by ID or index).");
        if (!indivIds.empty() && !hasBSFlag(buildFlags, GBF_POPMAP_IS_SAMPLES)) {
            api_exc_check(indivIds.size() == numIndividuals,
                          "Malformed input: individual IDs do not match the number of individuals");
            for (NodeID individual = 0; individual < indivIds.size(); individual++) {
                const auto& stringId = indivIds[individual];
                const auto& findIt = sampleToPop.find(stringId);
                if (findIt == sampleToPop.end()) {
                    std::stringstream ssErr;
                    ssErr << "Could not find population mapping for individual " << stringId;
                    throw std::runtime_error(ssErr.str());
                }
                const auto& popDescription = findIt->second;
                const auto popId = getPopId(popDescription);
                for (NodeID offset = 0; offset < ploidy; offset++) {
                    const NodeID sampleId = (individual * ploidy) + offset;
                    release_assert(sampleId < grg->numSamples());
                    grg->setPopulationId(sampleId, popId);
                }
            }
        } else {
            release_assert(grg->samplesAreOrdered()); // We're constructing a new GRG - this should always be true
            for (const auto& idAndPop : sampleToPop) {
                NodeID indivIndex = INVALID_NODE_ID;
                if (!parseExactUint32(idAndPop.first, indivIndex)) {
                    throw ApiMisuseFailure(
                        "Population mapping must be based on individual indices (because the GRG has no "
                        "individual IDs or you specified a JSON input)");
                }
                api_exc_check(indivIndex < grg->numIndividuals(), "Invalid individual index: " << indivIndex);
                const auto popId = getPopId(idAndPop.second);
                for (NodeIDSizeT hap = 0; hap < grg->getPloidy(); hap++) {
                    const NodeID sampleNodeId = (indivIndex * grg->getPloidy()) + hap;
                    grg->setPopulationId(sampleNodeId, popId);
                }
            }
        }
    }

    // Specified range.
    const auto actualRange = mutationIterator.getBpRange();
    grg->setSpecifiedBPRange({(BpPosition)actualRange.start(), (BpPosition)actualRange.end()});

    // Individual identifiers.
    if (!static_cast<bool>(buildFlags & GBF_NO_INDIVIDUAL_IDS)) {
        if (indivIds.empty()) {
            indivIds = mutationIterator.getIndividualIds();
        }
        if (indivIds.empty()) {
            GRGBS_LOG_OUTPUT("WARNING: No individual identifiers present in the input file" << std::endl);
        }
        for (const auto& ident : indivIds) {
            grg->addIndividualId(ident);
        }
    }

#undef GRGBS_LOG_OUTPUT
}

HaplotypeWindow createWindow(const size_t firstMutationIdx,
                             const size_t numMutations,
                             std::vector<HaplotypeVector>& window,
                             // This is the running vector of haplotype values per sample. So for example, sample 10
                             // would be sampleHapVects[10] = [hapIdx for window 0, hapIdx for window 1, ...]
                             std::vector<HapIdxList>& sampleHapVects,
                             size_t maxPrecomputed = 1024) {
    HaplotypeWindow result = {firstMutationIdx, firstMutationIdx + numMutations, {}, {}, {}, 0, {}};
    HapIdx nextHapIdx = 1;

    // The hap index 0 is always the empty vector (no mutations)
    result.hapMap.emplace(HaplotypeVector(window.at(0).size()), 0);

    for (NodeID sampleId = 0; sampleId < window.size(); sampleId++) {
        const auto inserted = result.hapMap.emplace(window.at(sampleId), nextHapIdx);
        // If we inserted it, it is new (unique so far).
        if (inserted.second) {
            nextHapIdx++;
        }
        const HapIdx samplesHapIdx = inserted.first->second;
        sampleHapVects[sampleId].emplace_back(samplesHapIdx);

        // Clear out the bitvector for this sample so we can reuse it for the next window.
        memset(window.at(sampleId).data(), 0, window.at(sampleId).size() * sizeof(HapVectorT));
    }

    const size_t numHaps = result.hapMap.size();
    release_assert(numHaps < MAX_FAST_HAPLOTYPES);
    result.distMatrix.resize(maxPrecomputed * maxPrecomputed, INVALID_HAP_DIST);

    // Move the haplotypes to a vector and order them by the haplotype index.
    for (const auto& hap : result.hapMap) {
        result.orderedHaps.emplace_back(hap.first);
    }
    release_assert(result.orderedHaps.size() == numHaps);
    auto hapsLessThan = [&](const HaplotypeVector& hap1, const HaplotypeVector& hap2) {
        return result.hapMap.at(hap1) < result.hapMap.at(hap2);
    };
    std::sort(result.orderedHaps.begin(), result.orderedHaps.end(), hapsLessThan);

    // Precompute the distances between all observed haplotypes.
    result.orderedHapCounts.resize(numHaps);
    for (size_t i = 0; i < numHaps; i++) {
        result.orderedHapCounts.at(i) = countBits(result.orderedHaps[i]);
    }
    result.precomputed = maxPrecomputed;

    DEBUG_PRINT("=== REGION ===\n");
    DEBUG_PRINT("Unique haplotypes: " << numHaps << std::endl);
    return std::move(result);
}

#ifdef DEBUG_SANITY_CHECKS
class UniqueSamplesCheck : public GRGVisitor {
public:
    UniqueSamplesCheck() = default;

    bool visit(const grgl::GRGPtr& grg,
               const grgl::NodeID nodeId,
               const grgl::TraversalDirection direction,
               const grgl::DfsPass dfsPass) override {
        if (dfsPass == DfsPass::DFS_PASS_BACK_AGAIN) {
            release_assert(direction == TraversalDirection::DIRECTION_DOWN);

            NodeIDSet mySampleSet;
            NodeIDList mySamples;
            size_t failures = 0;
            for (const auto& childId : grg->getDownEdges(nodeId)) {
                if (grg->isSample(childId)) {
                    mySamples.push_back(childId);
                } else {
                    for (const auto s : m_sampleLists.at(childId)) {
                        if (mySampleSet.find(s) != mySampleSet.end()) {
                            failures++;
                            // std::cout << "FAIL! nodeId=" << nodeId << ", child=" << childId << "\n";
                        }
                        mySamples.push_back(s);
                        mySampleSet.emplace(s);
                    }
                }
            }
            m_sampleLists.emplace(nodeId, std::move(mySamples));
            if (failures > 0) {
                m_failures.emplace(nodeId, failures);
            }
        }
        return true;
    }
    std::unordered_map<grgl::NodeID, NodeIDSizeT> m_failures;

private:
    std::unordered_map<grgl::NodeID, NodeIDList> m_sampleLists;
};
#endif

std::vector<size_t> hapsToMutIndices(const HapIdxList& hapList, const std::vector<HaplotypeWindow>& windowInfo) {
    std::vector<size_t> result;
    release_assert(hapList.size() == windowInfo.size());
    for (size_t i = 0; i < hapList.size(); i++) {
        const HapIdx hapIdx = hapList[i];
        DEBUG_PRINT("CHECK HAP (" << i << "," << hapIdx << "), window_first=" << windowInfo[i].firstMutationIdx
                                  << ": ");
        const HaplotypeVector& mutBitVect = windowInfo[i].orderedHaps.at(hapIdx);
        const auto& mutList = getBitsAsList(mutBitVect);
        release_assert(hapIdx != 0 || mutList.empty());
        for (const size_t mutIdx : mutList) {
            DEBUG_PRINT((mutIdx + windowInfo[i].firstMutationIdx) << ", ");
            result.push_back(mutIdx + windowInfo[i].firstMutationIdx);
        }
        DEBUG_PRINT("\n");
    }
    return std::move(result);
}

// Just a context object to simplify passing this information around.
struct HapWindowContext {
    size_t mutationCount() const { return allMutations.size() + directMap.size(); }

    // All mutations within the region spanned by the hap segments.
    std::vector<Mutation> allMutations;
    bool hasMissingData{false};
    // The mutations that are filtered out specifically to be directly mapped (low frequency).
    std::vector<MutationAndSamples> directMap;
    // The information for each of the hap segments (windows). There must be at least one.
    std::vector<HaplotypeWindow> windowInfo;
    // The actual haplotypes as bit vectors, this only contains _unique_ haplotypes.
    std::vector<HapIdxList> sampleHapVects;
};

enum StopAfterType {
    STOP_AFTER_HAPSEG_SUM = 0,         // When the sum of unique haplotype segments reaches T
    STOP_AFTER_MUT_COUNT = 1,          // When the mutation count (including missing data) reaches T
    STOP_AFTER_MUT_COUNT_NON_MISS = 2, // When the mutation count (WITHOUT missing data) reaches T
};

/**
 * Use the MutationIterator to get all hap segments of the given length.
 *
 * @return true if the MutationIterator has more mutations.
 */
bool getHapSegments(MutationIterator& mutIterator,
                    const size_t hapLength,
                    const size_t numSamples,
                    const double dropBelowThreshold,
                    const size_t stopAfter,
                    const StopAfterType stopAfterType,
                    HapWindowContext& hapContext) {
    release_assert(stopAfter > 0);
    size_t windex = 0;

    // If the threshold is <1.0, it is a frequency.
    size_t directMapBelowCt = 0;
    if (dropBelowThreshold < 1.0) {
        directMapBelowCt = (size_t)((double)numSamples * dropBelowThreshold);
    } else {
        directMapBelowCt = (size_t)dropBelowThreshold;
    }

    hapContext.sampleHapVects.resize(numSamples);
    std::vector<HaplotypeVector> window(numSamples, createHapVect(hapLength));
    size_t lastMutStart = 0;
    size_t windows = 0;

    // This is either mutations processed so far, or unique hap segments (sum) so far,
    // depending on stopAfterIsMutCount.
    size_t soFar = 0;

    bool done = false;
    size_t _ignore = 0;
    MutationAndSamples mutAndSamples;
    // The missing data Mutations always come first, so this tells us if the position of any _non-missing-data_
    // Mutation also has missing data.
    size_t lastPositionWithMissing = std::numeric_limits<size_t>::max();

    bool hasMoreMuts = false;
    while (!done && (hasMoreMuts = mutIterator.next(mutAndSamples, _ignore))) {
        const bool isMissingDataVariant = mutAndSamples.mutation.isMissing();
        const size_t position = mutAndSamples.mutation.getPosition();
        if (isMissingDataVariant) {
            lastPositionWithMissing = position;
            if (!hapContext.hasMissingData) {
                hapContext.hasMissingData = true;
            }
        }

        // We will only direct map mutations if there is no missing data at the site. Otherwise, tracking
        // the missingness NodeIDs across regular and direct mapping is a nightmare.
        if (mutAndSamples.samples.size() < directMapBelowCt && lastPositionWithMissing != position) {
            hapContext.directMap.emplace_back(std::move(mutAndSamples));
            continue;
        }

        hapContext.allMutations.push_back(std::move(mutAndSamples.mutation));
        for (size_t i = 0; i < mutAndSamples.samples.size(); i++) {
            setBit(window.at(mutAndSamples.samples[i]), windex);
        }
        windex++;

        if (windex == hapLength) {
            DEBUG_PRINT("WINDOW " << lastMutStart << "\n");
            hapContext.windowInfo.emplace_back(
                createWindow(lastMutStart, hapLength, window, hapContext.sampleHapVects));
            lastMutStart = hapContext.allMutations.size();
            windex = 0;
            windows++;

            // TODO: investigate whether this would be better to stop even with a partially full
            //       hapseg instead of only checking this on a full hapseg.
            // Stopping when we reach a certain unique haplotype sum.
            if (stopAfterType == STOP_AFTER_HAPSEG_SUM) {
                soFar += hapContext.windowInfo.back().orderedHaps.size();
            }
        }

        // Stopping when we reach a certain mutation threshold.
        if (stopAfterType == STOP_AFTER_MUT_COUNT) {
            soFar++;
        } else if (stopAfterType == STOP_AFTER_MUT_COUNT_NON_MISS && !isMissingDataVariant) {
            soFar++;
        }

        // NOTE: "SameSite" here doesn't exactly mean the position is identical, for VCF. For VCF, you can have
        //       two rows that have the same position, but the "missingness" affects each row independently, and
        //       it is really this "independence" that determines whether we consider them the same site.
        // We can only stop after we have flushed all variants at the current site, if there is
        // missing data (since we associate the variant with its missing data node).
        if ((soFar >= stopAfter) && !mutIterator.nextIsSameSite()) {
            done = true;
        }
    }
    if (windex > 0) {
        hapContext.windowInfo.push_back(createWindow(lastMutStart, windex, window, hapContext.sampleHapVects));
        windows++;
    }
    return hasMoreMuts;
}

size_t countUniqueHaps(HapWindowContext& hapContext) {
    size_t result = 0;
    for (size_t i = 0; i < hapContext.windowInfo.size(); i++) {
        result += hapContext.windowInfo.back().orderedHaps.size();
    }
    return result;
}

// A GRG stores information about coalescences, in order to compute X^T*X efficiently for GWAS
// calculations. This information is pretty cheap to calculate, since we construct the graph
// bottom-up and only use each node once.
void propagateCoalInformation(MutableGRGPtr& grg,
                              UnmanagedNodeData<NodeIDList>& nodeToIndivs,
                              const NodeID intersectionParent,
                              const NodeID leftParent,
                              const NodeID rightParent,
                              const NodeID leftNode,
                              const NodeIDList& rightNodes) {
    // We only track coalescences for diploids right now. Haploids don't need it, and polyploids are
    // tricky because we have to track more than just a list below (we need a map).
    if (grg->getPloidy() != PLOIDY_COAL_PROP) {
        return;
    }
    release_assert(intersectionParent != INVALID_NODE_ID);
    release_assert(leftNode != INVALID_NODE_ID);
    release_assert(!rightNodes.empty());

    // Get the RIGHT side individuals, from maybe multiple nodes. We count the coalescences
    // as we go. Everytime an individual is seen twice, it has coalesced (diploid), so we then
    // remove it since the parent nodes do not need to track the coalescence any further.
    NodeIDListUPtr uncoalescedIndivs = NodeIDListUPtr(new NodeIDList());
    const NodeIDSizeT rightCoalCount =
        getCoalsForParent(grg, nodeToIndivs, rightParent, rightNodes, *uncoalescedIndivs, /*implicitSamples=*/true);
    for (const auto& node : rightNodes) {
        nodeToIndivs.destroy(node);
    }

    // At this point:
    //  nodeToIndivs has the individuals that have not coalesced yet at rightParent
    //  rightCoalCount has the count of individuals that coalesced at rightParent
    //
    // intersectionParent also contains all of the above, so we'll reuse this information for that later.
    if (rightParent != INVALID_NODE_ID) {
        NodeIDListUPtr rightIndivs = NodeIDListUPtr(new NodeIDList(*uncoalescedIndivs));
        grg->setNumIndividualCoalsGrow(rightParent, rightCoalCount);
        nodeToIndivs.add(grg, rightParent, std::move(rightIndivs));
    }

    // Now process the LEFT side individuals, which will coalescence with the RIGHT side individuals
    // at the intersectionParent.
    // There are never any coalescences in the left parent, because it has a single child.
    const NodeIDList leftChildren = {leftNode};
    const NodeIDSizeT intersectCoalCount = getCoalsForParent(
        grg, nodeToIndivs, intersectionParent, leftChildren, *uncoalescedIndivs, /*implicitSamples=*/true);
    if (leftParent != INVALID_NODE_ID) {
        // This is kind of gross. getCoalsForParent() handles implicitSamples=true for most cases, but the left node is
        // a really special case that we are "cheating" on, because we know it only ever has a single child.
        if (grg->isSample(leftNode)) {
            nodeToIndivs.add(grg, leftParent, NodeIDListUPtr(new NodeIDList({leftNode / grg->getPloidy()})));
        } else if (nodeToIndivs.hasNode(leftNode)) {
            nodeToIndivs.add(grg, leftParent, std::move(nodeToIndivs.m_data.at(leftNode)));
        }
        grg->setNumIndividualCoalsGrow(leftParent, 0);
    }
    grg->setNumIndividualCoalsGrow(intersectionParent, intersectCoalCount + rightCoalCount);
    nodeToIndivs.add(grg, intersectionParent, std::move(uncoalescedIndivs));
    nodeToIndivs.destroy(leftNode);
}

MutableGRGPtr buildTree(HapWindowContext& context,
                        const size_t numSamples,
                        const size_t ploidy,
                        const bool isPhased,
                        GrgBuildFlags buildFlags,
                        double rebuildProportion = 0.10) {
    // Lambda that does hamming distance between nodes. Instead of passing around the vectors contains the
    // bloom filters / hashes, we use a BK-tree that has a distance callback between elements.
    auto compareNodeIds = [&](const NodeID& node1, const NodeID& node2) {
        const auto& hapVect1 = context.sampleHapVects.at(node1);
        const auto& hapVect2 = context.sampleHapVects.at(node2);
        size_t dist = 0;
        assert(hapVect1.size() == hapVect2.size());
        assert(hapVect1.size() == context.windowInfo.size());
        for (size_t i = 0; i < hapVect1.size(); i++) {
            dist += context.windowInfo[i].getDistance(hapVect1[i], hapVect2[i]);
        }
        return dist;
    };
    HaplotypeIndex hashIndex(compareNodeIds, rebuildProportion);

    NodeIDSet covered;
    NodeIDList levelNodes;

    MutableGRGPtr result = std::make_shared<MutableGRG>(numSamples, ploidy, isPhased);

    auto operationStartTime = std::chrono::high_resolution_clock::now();
    for (NodeID nodeId = 0; nodeId < numSamples; nodeId++) {
        hashIndex.add(nodeId);
        levelNodes.push_back(nodeId);
    }
    if (hasBSFlag(buildFlags, GBF_VERBOSE_OUTPUT)) {
        std::cout << STREAM_PUID << "** Building index took "
                  << std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::high_resolution_clock::now() -
                                                                           operationStartTime)
                         .count()
                  << " ms\n";
    }
    operationStartTime = std::chrono::high_resolution_clock::now();

    /* The algorithm generates multitrees that look like this:
     *
     *              leftParent  intersectNode     rightParent
     *                 \          |              /
     *                  \        / \           / \
     *                   \---\  /   --------> B   |
     *                         A         \------> C
     *
     * Where:
     *   intersectNode represents the ancestral haplotype shared by A, B, C
     *   rightParent represents the ancestral haplotype shared by B, C, but not in intersectNode
     *   leftParent represents the ancestral haplotype of A not in intersectNode
     */

    UnmanagedNodeData<NodeIDList> nodeToIndivs;
    size_t level = 1;
    bool createdNodes = true;
    while (createdNodes) {
        auto passStartTime = std::chrono::high_resolution_clock::now();
        if (hasBSFlag(buildFlags, GBF_VERBOSE_OUTPUT)) {
            std::cout << STREAM_PUID << "Pass " << level << " -- " << levelNodes.size() << std::endl;
        }
        NodeIDList nextLevelNodes;

        // For each "level", we increase the number of comparisons that can be done per query, because
        // the total number of comparisons should be shrinking each pass.
        const size_t maxComparePerQuery = std::max<size_t>(50, level * 50 * std::log2(numSamples));
        hashIndex.setMaxComparePerQuery(maxComparePerQuery);
        if (hasBSFlag(buildFlags, GBF_VERBOSE_OUTPUT)) {
            std::cout << "Restricting to " << maxComparePerQuery << " comparisons per query" << std::endl;
        }

        createdNodes = false;
        while (levelNodes.size() > 1) {
            auto nodeId = levelNodes.back();
            levelNodes.pop_back();

            // Skip nodes we've already covered. Note: we could relax this if we wanted to create
            // more complex graphs.
            auto coveredIt = covered.find(nodeId);
            if (coveredIt != covered.end()) {
                continue;
            }
            covered.insert(nodeId);

            // Find all similar nodes that create a "cluster" with this node, based on mutations

            // NOTE: this allows using nodes from the next level (recently created) as well as any previous
            // level, IF the node has not already been used as a child. This is CRITICAL to the performance
            // of this algorithm; specifically using nodes that were just recently created is important (think
            // of it as: unbalanced trees are important)
            NodeIDList similar = hashIndex.getMostSimilarNodes(nodeId, false);
            if (!similar.empty()) {
                // Pick the first element from similar as the representative. They should all be identical.
                NodeID first = similar.front();
                size_t isize = 0;
                size_t h1OnlySize = 0;
                size_t h2OnlySize = 0;
                HapIdxList hap1 = context.sampleHapVects.at(nodeId);
                HapIdxList hap2 = context.sampleHapVects.at(first);
                release_assert(hap1.size() == hap2.size());
                release_assert(hap1.size() == context.windowInfo.size());
                HapIdxList h1Only;
                HapIdxList h2Only;
                HapIdxList intersect;

                // Generate three output HapIdxLists: intersect, h1Only, h2Only.
                for (size_t k = 0; k < hap1.size(); k++) {
                    const HapIdx h1 = hap1[k];
                    const HapIdx h2 = hap2[k];
                    if (h1 == h2) {
                        intersect.emplace_back(h1);
                        h1Only.emplace_back(0);
                        h2Only.emplace_back(0);
                        isize += context.windowInfo[k].orderedHapCounts.at(h1);
                        assert(isize > 0 || h1 == 0);
                    } else {
                        HapIdx intersectHapIdx = INVALID_HAP_IDX;
                        HapIdx h1OnlyIdx = INVALID_HAP_IDX;
                        HapIdx h2OnlyIdx = INVALID_HAP_IDX;
                        size_t intersectBits = 0;
                        const HaplotypeVector& h1Hap = context.windowInfo[k].orderedHaps.at(h1);
                        const HaplotypeVector& h2Hap = context.windowInfo[k].orderedHaps.at(h2);
                        HaplotypeVector newHapVec = bitwiseIntersect(h1Hap, h2Hap, intersectBits);
                        if (intersectBits > 0) {
                            intersectHapIdx =
                                context.windowInfo[k].addOrGetHaplotype(std::move(newHapVec), intersectBits);

                            HaplotypeVector h1OnlyHap = context.windowInfo[k].orderedHaps.at(h1);
                            const size_t h1OnlyBits =
                                bitwiseSubtract(h1OnlyHap, context.windowInfo[k].orderedHaps.at(h2));
                            if (0 == h1OnlyBits) {
                                h1OnlyIdx = 0;
                            } else {
                                h1OnlyIdx = context.windowInfo[k].addOrGetHaplotype(std::move(h1OnlyHap), h1OnlyBits);
                            }
                            h1OnlySize += h1OnlyBits;

                            HaplotypeVector h2OnlyHap = context.windowInfo[k].orderedHaps.at(h2);
                            const size_t h2OnlyBits =
                                bitwiseSubtract(h2OnlyHap, context.windowInfo[k].orderedHaps.at(h1));
                            if (0 == h2OnlyBits) {
                                h2OnlyIdx = 0;
                            } else {
                                h2OnlyIdx = context.windowInfo[k].addOrGetHaplotype(std::move(h2OnlyHap), h2OnlyBits);
                            }
                            h2OnlySize += h2OnlyBits;

                            isize += intersectBits;
                        } else {
                            h1OnlyIdx = h1;
                            h1OnlySize += context.windowInfo[k].orderedHapCounts[h1];
                            h2OnlyIdx = h2;
                            h2OnlySize += context.windowInfo[k].orderedHapCounts[h2];

                            intersectHapIdx = 0;
                        }
                        intersect.emplace_back(intersectHapIdx);
                        release_assert(h1OnlyIdx != h2OnlyIdx || (h1OnlyIdx == 0 && h2OnlyIdx == 0));
                        h1Only.emplace_back(h1OnlyIdx);
                        h2Only.emplace_back(h2OnlyIdx);
                    }
                }
                release_assert(hap1.size() == intersect.size());
                release_assert(hap1.size() == h1Only.size());
                release_assert(hap1.size() == h2Only.size());

                // We create up to three nodes: (A & B), (A - B), (B - A) for any of them that are non-empty.
                if (isize > 0) {
                    const NodeID iNodeId = result->makeNode();
                    release_assert(iNodeId >= numSamples);
                    context.sampleHapVects.emplace_back(intersect);
                    nextLevelNodes.push_back(iNodeId);
                    hashIndex.add(iNodeId);

                    result->connect(iNodeId, nodeId);
                    for (const NodeID similarId : similar) {
                        release_assert(covered.find(similarId) == covered.end());
                        result->connect(iNodeId, similarId);
                    }

                    // Add nodes for "only h1" and "only h2", i.e. things not in the intersection.
                    // We only look at this if intersection is non-zero, because otherwise "only h1" is just h1, etc.
                    NodeID h1SubNodeId = INVALID_NODE_ID;
                    if (h1OnlySize > 0) {
                        h1SubNodeId = result->makeNode();
                        context.sampleHapVects.emplace_back(h1Only);
                        result->connect(h1SubNodeId, nodeId);
                    }
                    NodeID h2SubNodeId = INVALID_NODE_ID;
                    if (h2OnlySize > 0) {
                        h2SubNodeId = result->makeNode();
                        context.sampleHapVects.emplace_back(h2Only);
                        for (const NodeID similarId : similar) {
                            result->connect(h2SubNodeId, similarId);
                        }
                    }
                    // Only the intersection node is added to the hashIndex (to become a child of another node),
                    // so we only need to save individual info for it.
                    propagateCoalInformation(result, nodeToIndivs, iNodeId, h1SubNodeId, h2SubNodeId, nodeId, similar);
                }

                for (const NodeID similarId : similar) {
                    covered.insert(similarId);
                }
                createdNodes = true;
            }
        }
        level++;
        levelNodes = std::move(nextLevelNodes);
        if (hasBSFlag(buildFlags, GBF_VERBOSE_OUTPUT)) {
            hashIndex.emitStats(std::cerr);
        }

        if (hasBSFlag(buildFlags, GBF_VERBOSE_OUTPUT)) {
            std::cout << STREAM_PUID << "Pass took "
                      << std::chrono::duration_cast<std::chrono::milliseconds>(
                             std::chrono::high_resolution_clock::now() - passStartTime)
                             .count()
                      << " ms\n";
        }
    }

    size_t totalHaps = 0;
    for (size_t i = 0; i < context.windowInfo.size(); i++) {
        totalHaps += context.windowInfo[i].hapMap.size();
    }
    if (hasBSFlag(buildFlags, GBF_VERBOSE_OUTPUT)) {
        std::cout << STREAM_PUID << "Unique haplotype segments AFTER buildTree: " << totalHaps << "\n";
        std::cout << STREAM_PUID << "** Constructing tree took "
                  << std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::high_resolution_clock::now() -
                                                                           operationStartTime)
                         .count()
                  << " ms\n";
        hashIndex.emitStats(std::cerr);
    }

    // Unless requested not to, perform tree-based mutation mapping. This is cheaper than calling
    // MapMutations(), but does not create as good of hierarchy.
    if (!hasBSFlag(buildFlags, GBF_NO_TREE_MAP)) {
        const auto mutStartTime = std::chrono::high_resolution_clock::now();

        // Collect the mapping from mutation to the root nodes needing it.
        std::vector<NodeIDList> mutIndexToNodes(context.allMutations.size());
        for (const NodeID rootId : result->getRootNodes()) {
            size_t haps = 0;
            assert(result->getPloidy() != PLOIDY_COAL_PROP || nodeToIndivs.hasNode(rootId) || rootId < numSamples);
            std::vector<size_t> mutIndices = hapsToMutIndices(context.sampleHapVects[rootId], context.windowInfo);
            DEBUG_PRINT("Root " << rootId << " has " << mutIndices.size() << " mutations\n");
            for (const size_t mutIndex : mutIndices) {
                mutIndexToNodes[mutIndex].push_back(rootId);
            }
        }

        // Now create the mutation nodes and connect them. TODO: in the future we might want to call
        // MapMutations with non-sample nodes as the seeds and let it do the work here, which might
        // give us much better hierarchy.
        std::pair<BpPosition, NodeID> currentMissing = {INVALID_POSITION, INVALID_NODE_ID};
        BpPosition currentPosition = INVALID_POSITION;
        for (size_t mutIdx = 0; mutIdx < mutIndexToNodes.size(); mutIdx++) {
            const auto& nodeList = mutIndexToNodes[mutIdx];
            NodeID mutNode = INVALID_NODE_ID;
            bool needNewNode = false;
            if (!nodeList.empty()) {
                needNewNode = nodeList.size() > 1;
                mutNode = needNewNode ? result->makeNode() : nodeList.front();
            }
            const Mutation& mut = context.allMutations.at(mutIdx);
            const auto pos = mut.getPosition();
            if (mut.isMissing()) {
                // This happens if either: (1) there is a bug in MutationIterator (unlikely), or (2) the input
                // contains multiple missing data rows, either IGD or VCF.
                api_exc_check(currentPosition != pos,
                              "ERROR: Input file contains multiple missing data rows for position "
                                  << pos << "; use 'bcftools norm' to collapse VCF rows for VCF files.");
                currentMissing = {pos, mutNode};
                DEBUG_PRINT("Adding missingness node " << mut.getPosition() << " to ");
            } else {
                const NodeID missNode = (currentMissing.first == pos) ? currentMissing.second : INVALID_NODE_ID;
                result->addMutation(mut, mutNode, missNode);
                DEBUG_PRINT("Adding mutation " << mut.getPosition() << ", " << mut.getAllele() << " to ");
            }
            if (needNewNode && mutNode != INVALID_NODE_ID) {
                for (const NodeID childNode : nodeList) {
                    DEBUG_PRINT(childNode << ", ");
                    result->connect(mutNode, childNode);
                }

                // Update the coalescence information for the newly create mutation node.
                if (ploidy == PLOIDY_COAL_PROP) {
                    NodeIDListUPtr uncoalescedIndividuals = NodeIDListUPtr(new NodeIDList());
                    const NodeIDSizeT mutNodeCoals = getCoalsForParent(
                        result, nodeToIndivs, mutNode, nodeList, *uncoalescedIndividuals, /*implicitSamples=*/true);
                    result->setNumIndividualCoalsGrow(mutNode, mutNodeCoals);
                    nodeToIndivs.add(result, mutNode, std::move(uncoalescedIndividuals));
                }
            }
            DEBUG_PRINT("\n");
            currentPosition = mut.getPosition();
        }
        if (hasBSFlag(buildFlags, GBF_VERBOSE_OUTPUT)) {
            std::cout << STREAM_PUID << "Adding mutations took "
                      << std::chrono::duration_cast<std::chrono::milliseconds>(
                             std::chrono::high_resolution_clock::now() - mutStartTime)
                             .count()
                      << " ms\n";
        }
    }
    return result;
}

// Just map the given mutations and their samples directly as edges. This is equivalent to the
// sparse matrix representation of these mutations+samples.
void directMap(MutableGRGPtr& grg, const std::vector<MutationAndSamples>& toBeMapped) {
    UnmanagedNodeData<NodeIDList> nodeToIndivs;
    for (const MutationAndSamples& pair : toBeMapped) {
        const NodeID mutNode = grg->makeNode();
        grg->addMutation(pair.mutation, mutNode);
        for (const NodeID sampleId : pair.samples) {
            grg->connect(mutNode, sampleId);
        }
        if (grg->getPloidy() == PLOIDY_COAL_PROP) {
            NodeIDList uncoalescedIndividuals;
            const NodeIDSizeT mutNodeCoals = getCoalsForParent(
                grg, nodeToIndivs, mutNode, pair.samples, uncoalescedIndividuals, /*implicitSamples=*/true);
            grg->setNumIndividualCoalsGrow(mutNode, mutNodeCoals);
        }
    }
}

// Given a number of samples, compute the optimal value for the sum(unique hap segments) per tree.
// This comes from experiments on multiple datasets, and then performing a linear regression.
double getOptimalHapSegSum(const size_t numSamples, const double multiplier) {
    // We bound the result to keep it sane on outlier cases (like small test case datasets, e.g.)
    constexpr double MIN_HAPSUM = 1000;
    constexpr double MAX_HAPSUM = 20000;

    // The regression was between x=log(numSamples) and y=sum(unique hap segments), because we
    // expect the unique variants in the dataset to grow logarithmically w/r/t number of samples.
    constexpr double slope = 2383.46;
    constexpr double intercept = -18143.49;
    const double predictedValue = (slope * std::log(numSamples)) + intercept;

    // The multiplier is used to choose non-optimal values, e.g. for speeding up an analysis at
    // the cost of producing less compressed files.
    return std::min(MAX_HAPSUM, std::max(MIN_HAPSUM, predictedValue * multiplier));
}

std::string getTreeGRGName(const std::string& totalOutputName, size_t treeNumber) {
    std::stringstream ssOut;
    ssOut << totalOutputName << ".tree_" << treeNumber;
    return ssOut.str();
}

/**
 * Collects data for the next tree, and computes how big each tree should be according to
 * a requested number of trees or (automatically) by the amount of diversity in the region.
 *
 * Just an abstraction that makes the main tree-building loop less cluttered/complex.
 *
 * The typical scenario is that treeCount is not specified (0), and we detect how many trees to use
 * based on the haplotype diversity of the region(s).
 */
class TreeDataCollector {
public:
    TreeDataCollector(MutationIterator& mutIterator,
                      const size_t treeCount,
                      const size_t hapLength,
                      double noTreeBelowThreshold,
                      const GrgBuildFlags buildFlags)
        : m_iterator(mutIterator),
          m_hapLength(hapLength),
          m_noTreeBelowThreshold(noTreeBelowThreshold),
          m_treeCount(treeCount),
          m_autoTreeCount(treeCount == 0) {
        // Get the metadata from the mutation iterator and compute all our constants.
        size_t numIndividuals = 0;
        m_iterator.getMetadata(m_ploidy, numIndividuals, m_isPhased);
        m_numSamples = numIndividuals * m_ploidy;
        m_totalMuts = m_iterator.countMutations();

        const double hapSumMultiplier =
            hasBSFlag(buildFlags, GBF_TREES_FASTER1) ? 0.75 : (hasBSFlag(buildFlags, GBF_TREES_FASTER2) ? 0.5 : 1.0);
        m_targetHapSegSum = static_cast<size_t>(getOptimalHapSegSum(m_numSamples, hapSumMultiplier));
    }

    bool getDataForNextTree(HapWindowContext& context) {
        if (m_totalMuts == 0) {
            return false;
        }
        bool hasMoreMuts = false;
        StopAfterType stopAfterType = STOP_AFTER_HAPSEG_SUM;
        size_t stopAfter = 0;
        // Automatic tree determination == use the total number of unique haplotypes.
        if (m_autoTreeCount) {
            release_assert(m_targetHapSegSum > 0);
            stopAfter = m_targetHapSegSum;
            stopAfterType = STOP_AFTER_HAPSEG_SUM;
        } else {
            release_assert(m_treeCount > 0);
            if (m_treesSoFar == (m_treeCount - 1)) {
                stopAfter = std::numeric_limits<size_t>::max();
            } else {
                stopAfter = ((m_totalMuts + (m_treeCount - 1)) / m_treeCount);
            }
            stopAfterType =
                (m_iterator.countsMissingAsVariants() ? STOP_AFTER_MUT_COUNT : STOP_AFTER_MUT_COUNT_NON_MISS);
        }
        // stopAfter is in terms of NON-MISSINGNESS VARIANTS.
        hasMoreMuts = getHapSegments(
            m_iterator, m_hapLength, m_numSamples, m_noTreeBelowThreshold, stopAfter, stopAfterType, context);
        m_mutsSoFar += context.mutationCount();
        // If we have missing data and cannot easily count the missingness (e.g., VCF), then we cannot
        // verify that our number of variants matches our observed count.
        release_assert((context.hasMissingData && !m_iterator.countsMissingAsVariants()) || m_mutsSoFar <= m_totalMuts);

        m_treesSoFar++;
        return hasMoreMuts;
    }

    // NOTE: This will be innaccurate in the presence of VCF + missing data.
    size_t approxRemainingTrees() const { return roundUpToMultiple<size_t>(m_totalMuts, m_mutsSoFar) / m_mutsSoFar; }

    size_t numSamples() const { return m_numSamples; }

    size_t ploidy() const { return m_ploidy; }

    bool isPhased() const { return m_isPhased; }

    size_t targetHapSegSum() const { return m_autoTreeCount ? m_targetHapSegSum : 0; }

protected:
    MutationIterator& m_iterator;
    const size_t m_hapLength;
    const double m_noTreeBelowThreshold;
    const size_t m_treeCount;
    const bool m_autoTreeCount;
    size_t m_numSamples{};
    size_t m_ploidy{};
    bool m_isPhased{};
    size_t m_targetHapSegSum{};
    size_t m_totalMuts{};
    size_t m_treesSoFar{};
    size_t m_mutsSoFar{};
};

/**
 * Create a GRG from a tabular data file (IGD, BGEN, VCF, ...).
 *
 * @param[in] filePrefix A file prefix that is gauranteed to be unique in some meaningful way to the
 *      user. For example, if the user builds to GRGs from the same input, but gives them different
 *      output names, then you can use the output name as a unique prefix.
 * @param[in] sampleFile The input file containing tabular data.
 * @param[in] genomeRange The range of the genome, as defined by the input file, that this GRG will
 *      cover.
 * @param[in] hapLength TODO remove?
 * @param[in] buildFlags
 * @param[in] itFlags
 * @param[in] treeCount The number of trees to span the region with, or 0 if it should automatically
 *      detect the optimal number of trees.
 * @param[in] noTreeBelowThreshold Don't both trying to create tree hierarchy for mutations that have
 *      a count or frequency below this threshold. If this threshold is less than 1.0 then this is
 *      treated as a frequency. Otherwise it is treated as a count.
 * @param[in] sampleToPop Map from either individual identifier (string) to population identifier (string),
 *      or sample index (string parseable as an int) to population identifier (string). You can use the
 *      build flag GBF_POPMAP_IS_SAMPLES to force this latter situation.
 * @param[in] rebuildProportion When the proportion of deleted nodes in the BK-Tree reaches this
 *      threshold, rebuild the BK-Tree.
 */
MutableGRGPtr fastGRGFromSamples(const std::string& filePrefix,
                                 const std::string& sampleFile,
                                 FloatRange& genomeRange,
                                 GrgBuildFlags buildFlags,
                                 MutationIteratorFlags itFlags,
                                 const size_t treeCount,
                                 double noTreeBelowThreshold,
                                 const std::map<std::string, std::string>& sampleToPop,
                                 const std::vector<std::string>& orderedPops,
                                 const double rebuildProportion) {
    // TODO:
    // 1. Make the datatype for these haplotype segments a fixed size array. Now that we are using
    //    this for automatic parameter detection, we can't change it without extra work.
    // 2. Since length is ~256, look into doing calculations using SSE/AVX.
    constexpr size_t hapLength = FIXED_HAP_LENGTH;
    static_assert(MAX_FAST_HAP_LENGTH == 254, "Fix below exception text if changing this size.");
    release_assert(hapLength <= MAX_FAST_HAP_LENGTH);

#define FAST_GRG_OUTPUT(msg)                                                                                           \
    do {                                                                                                               \
        if (hasBSFlag(buildFlags, GBF_VERBOSE_OUTPUT)) {                                                               \
            std::cerr << STREAM_PUID << msg << std::flush;                                                             \
        }                                                                                                              \
    } while (0)
#if 0
#define DUMP_HAP_SEG(hapContext)                                                                                       \
    do {                                                                                                               \
        std::cout << "Unique Hapsegments: \n";                                                                         \
        for (size_t i = 0; i < (hapContext).windowInfo.size(); i++) {                                                  \
            std::cout << i << ": " << (hapContext).windowInfo[i].hapMap.size() << "\n";                                \
        }                                                                                                              \
    } while (0)
#else
#define DUMP_HAP_SEG(hapContext)
#endif
#define CANNOT_EXIST(filename)                                                                                         \
    do {                                                                                                               \
        if (pathExists(filename)) {                                                                                    \
            std::stringstream ssErr;                                                                                   \
            ssErr << "Will not overwrite existing file: " << (filename);                                               \
            throw std::runtime_error(ssErr.str());                                                                     \
        }                                                                                                              \
    } while (0)

    std::shared_ptr<grgl::MutationIterator> mutIterator = makeMutationIterator(sampleFile, genomeRange, itFlags);

    // Algorithm:
    // 1. Get the hap segments.
    //    1b. Unphased data only: pseudo-phase the hap segments by swapping mutations.
    // 2. Create a BK-Tree that computes distance over and between hap segments.
    //    2b. Unphased data only: pseudo-phase the haplotypes by swpping hap segments.
    // 3. Build the graph using the hap lists instead of mut lists
    // 4. Map mutations to the relevant root nodes of the graph
    //
    // If we filter out LF mutations, we expect haplotype sharing to be even larger (at lower levels of the tree).
    // We could build a GRG for HF and LF separately and then merge them.
    // We could filter out LF mutations and just use MapMutations to add them (though we will likely lose all
    // kinds of hierarchy doing this). The LF mutations create more unique haplotypes, but can be useful.

    TreeDataCollector treeData(*mutIterator, treeCount, hapLength, noTreeBelowThreshold, buildFlags);

    std::list<std::string> treeFiles;
    bool hasMoreData = true;
    while (hasMoreData) {
        HapWindowContext hapContext;
        const auto readStartTime = std::chrono::high_resolution_clock::now();
        hasMoreData = treeData.getDataForNextTree(hapContext);
        if (hapContext.mutationCount() > 0) {
            FAST_GRG_OUTPUT("Windows: " << hapContext.windowInfo.size() << "\n");
            FAST_GRG_OUTPUT("Unique hap segments: " << countUniqueHaps(hapContext)
                                                    << " (target=" << treeData.targetHapSegSum() << ")");
            FAST_GRG_OUTPUT("Read input data in " << std::chrono::duration_cast<std::chrono::milliseconds>(
                                                         std::chrono::high_resolution_clock::now() - readStartTime)
                                                         .count()
                                                  << " ms\n");
            DUMP_HAP_SEG(hapContext);
            FAST_GRG_OUTPUT("Approximately " << treeData.approxRemainingTrees() << " trees remaining to be built\n");

            MutableGRGPtr tree = buildTree(hapContext,
                                           treeData.numSamples(),
                                           treeData.ploidy(),
                                           treeData.isPhased(),
                                           buildFlags,
                                           rebuildProportion);
            if (!hasBSFlag(buildFlags, GBF_NO_TREE_MAP)) {
                directMap(tree, hapContext.directMap);
            }
            const std::string treeFilename = getTreeGRGName(filePrefix, treeFiles.size());
            CANNOT_EXIST(treeFilename);
            saveGRG(tree, treeFilename, /*allowSimplify=*/!hasBSFlag(buildFlags, GBF_NO_SIMPLIFY));
            treeFiles.push_back(treeFilename);
        } else {
            release_assert(!hasMoreData);
        }
    }
    FAST_GRG_OUTPUT("Final tree count of " << treeFiles.size() << "\n");

#ifndef NDEBUG
    size_t _ignore_debug = 0;
    MutationAndSamples mutAndSamples;
    assert(!mutIterator->next(mutAndSamples, _ignore_debug));
#endif

#ifdef DEBUG_SANITY_CHECKS
    UniqueSamplesCheck tmp;
    result->visitDfs(tmp, TraversalDirection::DIRECTION_DOWN, result->getRootNodes());
    for (auto pair : tmp.m_failures) {
        std::cout << "FAIL: " << pair.first << " has " << pair.second << " failures\n";
    }
#endif

    const auto mergeStartTime = std::chrono::high_resolution_clock::now();
    MutableGRGPtr result;
    if (treeFiles.empty()) {
        result = std::make_shared<MutableGRG>(treeData.numSamples(), treeData.ploidy(), treeData.isPhased());
    } else {
        result = loadMutableGRG(treeFiles.front());
    }
    if (treeFiles.size() > 1) {
        std::list<std::string> toMerge = treeFiles;
        toMerge.pop_front();
        // We ignore range violations because the way we build trees above may overlap at the first/last
        // mutation of each tree.
        result->merge(
            toMerge, /*combineNodes=*/true, /*useSampleSets=*/false, /*verbose=*/false, /*ignoreRangeViolations=*/true);
    }
    for (const auto& filename : treeFiles) {
        deleteFile(filename);
    }
    FAST_GRG_OUTPUT("Merged trees in " << std::chrono::duration_cast<std::chrono::milliseconds>(
                                              std::chrono::high_resolution_clock::now() - mergeStartTime)
                                              .count()
                                       << " ms\n");

    const auto infoStartTime = std::chrono::high_resolution_clock::now();
    addExtraInfoToGRG(result, *mutIterator, buildFlags, sampleToPop, orderedPops);
    FAST_GRG_OUTPUT("Added GRG metadata (info) in " << std::chrono::duration_cast<std::chrono::milliseconds>(
                                                           std::chrono::high_resolution_clock::now() - infoStartTime)
                                                           .count()
                                                    << " ms\n");

#undef FAST_GRG_OUTPUT
    return result;
}

} // namespace grgl
