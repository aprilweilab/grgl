#include <gtest/gtest.h>
#include <stdexcept>
#include <random>

#include "grgl/common.h"
#include "grgl/grg.h"
#include "fast_build.h"
#include "grgl/grgnode.h"
#include "grgl/mut_iterator.h"
#include "grgl/mutation.h"
#include "grgl/serialize.h"
#include "testing_utilities.h"

using namespace grgl;

inline std::string randomVcfLine(size_t position, size_t numIndivs, size_t missingWeight = 0) {
    //static std::random_device randDevice;
    static std::mt19937 generator(42);

    std::uniform_int_distribution<size_t> fnSampler(0, 3 + missingWeight);
    std::stringstream ss;
    ss << "1\t" << position << "\tV1\tA\tC\t.\tPASS\t.\tGT";
    for (size_t i = 0; i < numIndivs; i++) {
        size_t allele = fnSampler(generator);
        if (allele >= 4) {
            ss << "\t.|.";
        } else {
            ss << "\t" << (allele & 0x1U) << "|" << ((allele & 0x2U) >> 1U);
        }
    }
    ss << "\n";
    return ss.str();
}

TEST(Construct, WithPopIds) {
    std::string vcfHeaderString =
        "##fileformat=VCFv4.2\n"
        "##source=TEST\n"
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tX1\tX2\tX3\tA1\tA2\tB4\tZ1\n"
    ;
    const size_t numIndividuals = 7;
    std::stringstream vcfFileSS;
    vcfFileSS << vcfHeaderString;
    vcfFileSS << randomVcfLine(60000, numIndividuals);
    vcfFileSS << randomVcfLine(60001, numIndividuals);
    vcfFileSS << randomVcfLine(60002, numIndividuals);
    vcfFileSS << randomVcfLine(60003, numIndividuals);
    vcfFileSS << randomVcfLine(60004, numIndividuals);
    vcfFileSS << randomVcfLine(60005, numIndividuals);
    vcfFileSS << randomVcfLine(60006, numIndividuals);
    auto filename = writeTempFile(vcfFileSS.str(), ".vcf");
    std::map<std::string, std::string> indivIdToPop;
    FloatRange fullRange;

    // Test1: Incomplete individual -> population map
    indivIdToPop.emplace("Z1", "Population2");
    indivIdToPop.emplace("X1", "Population4");
    EXPECT_THROW(fastGRGFromSamples("test_1", filename, fullRange, GBF_EMPTY, MIT_FLAG_FORCE,
        1, 0.0, indivIdToPop), std::runtime_error);

    // Test2: Complete individual -> population map
    indivIdToPop.emplace("A2", "Population3");
    indivIdToPop.emplace("X2", "Population1");
    indivIdToPop.emplace("B4", "Population3");
    indivIdToPop.emplace("A1", "Population1");
    indivIdToPop.emplace("X3", "Population4");
    auto grg = fastGRGFromSamples("test_2", filename, fullRange, GBF_EMPTY, MIT_FLAG_FORCE,
        1, 0.0, indivIdToPop);
    ASSERT_EQ(grg->numSamples(), numIndividuals*2);
    auto popDescriptions = grg->getPopulations();
    ASSERT_EQ(popDescriptions.size(), 4);
    ASSERT_EQ(popDescriptions[0], "Population4"); // Based on order of individuals in file
    // Test a bunch of sample nodes
    ASSERT_EQ(popDescriptions.at(grg->getPopulationId(0)), "Population4");
    ASSERT_EQ(popDescriptions.at(grg->getPopulationId(12)), "Population2");
    ASSERT_EQ(popDescriptions.at(grg->getPopulationId(13)), "Population2");
    ASSERT_EQ(popDescriptions.at(grg->getPopulationId(8)), "Population3");

	remove_file(filename);
}

TEST(Construct, MissingData) {
    std::string vcfHeaderString =
        "##fileformat=VCFv4.2\n"
        "##source=TEST\n"
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tX1\tX2\tX3\tA1\tA2\tB4\tZ1\tZ2\tZ3\tZ4\n"
    ;
    const size_t numIndividuals = 10;
    std::stringstream vcfFileSS;
    vcfFileSS << vcfHeaderString;
    vcfFileSS << randomVcfLine(1, numIndividuals, 10);
    vcfFileSS << randomVcfLine(1, numIndividuals, 10);
    vcfFileSS << randomVcfLine(2, numIndividuals, 10);
    auto filename = writeTempFile(vcfFileSS.str(), ".vcf");
    FloatRange range;
    const auto itFlags = MIT_FLAG_EMIT_MISSING_DATA|MIT_FLAG_FORCE;

    // Test 1: We have missing data for multiple rows (mutations) -- NOT SUPPORTED!
    EXPECT_THROW(fastGRGFromSamples("test_miss_1", filename, range, GBF_EMPTY, itFlags, 2, 0.0, {}),
        ApiMisuseFailure);


    // Test 2: Valid file with lots of missingness, 2 trees
    vcfFileSS.str("");
    vcfFileSS.clear();
    vcfFileSS << vcfHeaderString;
    vcfFileSS << randomVcfLine(1, numIndividuals, 10);
    vcfFileSS << randomVcfLine(2, numIndividuals, 10);
    vcfFileSS << randomVcfLine(3, numIndividuals, 10);
    vcfFileSS << randomVcfLine(4, numIndividuals, 10);
    vcfFileSS << randomVcfLine(5, numIndividuals, 10);
    vcfFileSS << randomVcfLine(6, numIndividuals, 10);
    vcfFileSS << randomVcfLine(7, numIndividuals, 10);
    vcfFileSS << randomVcfLine(8, numIndividuals, 10);
    filename = writeTempFile(vcfFileSS.str(), ".vcf");

    // Force 2 trees; ensure that all variants show up
    auto grg = fastGRGFromSamples("test_miss_1", filename, range, GBF_EMPTY, itFlags, 2, 0.0, {});
    ASSERT_EQ(grg->numMutations(), 8);
    // All nodes should have some missing data! (we use a fixed random seed for determinism, the ratio
    // of missingness probability is high enough to ensure this)
    NodeIDSet missNodes;
    for (auto triple : grg->getMutationsToNodeOrdered<GRG::MutNodeMiss>()) {
        const auto missingnessNode = std::get<2>(triple);
        ASSERT_NE(missingnessNode, INVALID_NODE_ID);
        missNodes.emplace(missingnessNode);
    }
    ASSERT_EQ(missNodes.size(), 8); // No duplicate missingness nodes

    // Test 3: Same VCF file, but build a bunch of GRGs, one for each position, and then merge.
    std::list<std::string> grgFiles;
    for (size_t i = 1; i <= 8; i++) {
        std::stringstream ssFn;
        range = {(double)i, (double)i+1};
        const auto grg = fastGRGFromSamples("tmp_miss_part", filename, range, GBF_EMPTY, itFlags, 0, 0.0, {});
        ssFn << "test_miss_part_" << i << ".grg";
        saveGRG(grg, ssFn.str(), true);
        grgFiles.emplace_back(ssFn.str());
    }
    MutableGRGPtr mergedGRG = loadMutableGRG(grgFiles.front());
    grgFiles.pop_front();
    mergedGRG->merge(grgFiles);
    ASSERT_EQ(mergedGRG->numMutations(), 8);
    for (auto triple : mergedGRG->getMutationsToNodeOrdered<GRG::MutNodeMiss>()) {
        const auto missingnessNode = std::get<2>(triple);
        ASSERT_NE(missingnessNode, INVALID_NODE_ID);
    }

	remove_file(filename);
}

