#pragma once

// ================================
// CBS3D
//
// INPUT ROUTINES FOR THE THREE-DIMENSIONAL CBS SOLVER.
//
// THE FOLLOWING CASE FILES ARE READ:
//
//     .plt       TETRAHEDRAL MESH AND BOUNDARY FACES
//     .bco       BOUNDARY-CONDITION DEFINITIONS
//     .par       SOLVER AND PHYSICAL PARAMETERS
//     .material  MATERIAL NUMBER ASSIGNED TO EACH ELEMENT
//     .matprop   MATERIAL PROPERTIES
//
// THE MATERIAL FILES ARE REQUIRED ONLY WHEN MATERIAL PROPERTIES ARE ENABLED.
// ================================

#include "cbs/core/CBSStateSI.hpp"
#include "cbs/core/CaseFiles.hpp"

#include <string>

namespace cbs
{
    class MeshIO
    {
    public:
        static void readAll(
            const std::string& case_name,
            CBSStateSI& state);

    private:
        static void readSizes(
            const CaseFiles& files,
            CBSStateSI& state);

        static void readMeshFile(
            const CaseFiles& files,
            CBSStateSI& state);

        static void readBoundaryFile(
            const CaseFiles& files,
            CBSStateSI& state);

        static void readParameterFile(
            const CaseFiles& files,
            CBSStateSI& state);

        static void readMaterialFile(
            const CaseFiles& files,
            CBSStateSI& state);

        static void readMaterialPropertyFile(
            const CaseFiles& files,
            CBSStateSI& state);

        static void initialiseFields(
            CBSStateSI& state);
    };
}