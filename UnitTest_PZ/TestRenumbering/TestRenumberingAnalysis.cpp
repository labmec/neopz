#include "TPZContBufferedStream.h"
#include "TPZLinearAnalysis.h"
#include "pzcmesh.h"
#include "pzgmesh.h"

#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators_all.hpp>
#include <stdexcept>

TEST_CASE("Analysis preserves the selected renumbering scheme in a stream",
          "[renumbering][analysis][persistence]")
{
    const auto scheme = GENERATE(
        RenumType::ENone, RenumType::EDefault, RenumType::ESloan,
        RenumType::ECutHillMcKee, RenumType::ECutHillMcKeeFast,
        RenumType::EMetis, RenumType::ELegacySloan,
        RenumType::EBoostCuthillMcKee, RenumType::EBoostCuthillMcKeeExpensive,
        RenumType::EBoostSloan, RenumType::EBoostCuthillMcKeeCompressed);

    TPZLinearAnalysis source;
    source.Solution().SetSolType(EReal);
    source.Rhs().SetSolType(EReal);
    source.SetRenumbering(scheme);
    source.SetTime(2.5);

    TPZContBufferedStream stream;
    source.Write(stream, 0);
    TPZLinearAnalysis restored;
    restored.Read(stream, nullptr);

    REQUIRE(restored.GetRenumbering() == scheme);
    REQUIRE(restored.GetTime() == 2.5);
    REQUIRE(stream.Size() == 0);
}

TEST_CASE("Analysis rejects an invalid serialized renumbering scheme",
          "[renumbering][analysis][persistence]")
{
    TPZLinearAnalysis source;
    source.Solution().SetSolType(EReal);
    source.Rhs().SetSolType(EReal);
    source.SetRenumbering(static_cast<RenumType>(
        static_cast<int>(RenumType::EBoostCuthillMcKeeCompressed) + 1));

    TPZContBufferedStream stream;
    source.Write(stream, 0);
    TPZLinearAnalysis restored;
    REQUIRE_THROWS_AS(restored.Read(stream, nullptr), std::runtime_error);
}

TEST_CASE("Attaching a mesh preserves or changes the selected scheme explicitly",
          "[renumbering][analysis]")
{
    TPZGeoMesh geometry;
    TPZCompMesh mesh(&geometry);
    TPZLinearAnalysis analysis(&mesh, RenumType::ENone);

    analysis.SetRenumbering(RenumType::ECutHillMcKee);
    analysis.SetCompMesh(&mesh, RenumType::ENone);
    REQUIRE(analysis.GetRenumbering() == RenumType::ECutHillMcKee);

    analysis.SetCompMesh(&mesh, RenumType::EDefault);
    REQUIRE(analysis.GetRenumbering() == RenumType::ECutHillMcKee);

    analysis.SetCompMesh(&mesh, RenumType::ESloan);
    REQUIRE(analysis.GetRenumbering() == RenumType::ESloan);

    analysis.SetRenumbering(RenumType::ENone);
    analysis.SetCompMesh(&mesh, RenumType::EDefault);
    REQUIRE(analysis.GetRenumbering() == RenumType::ENone);
}
