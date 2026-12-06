#pragma once

// ================================
// CBS3D
//
// FILE NAMES ASSOCIATED WITH ONE SOLVER CASE.
//
// A CASE IS IDENTIFIED BY ONE COMMON BASE NAME. THE COMPLETE INPUT-FILE NAMES
// ARE OBTAINED BY APPENDING THE REQUIRED EXTENSION:
//
//     <case>.par        numerical and physical controls
//     <case>.plt        tetrahedral mesh and boundary faces
//     <case>.bco        boundary-flag to solver-BC mapping
//     <case>.var        restart solution fields
//     <case>.material   material number assigned to each element
//     <case>.matprop    density, heat capacity, conductivity, viscosity
//                      AND VOLUMETRIC HEAT-SOURCE PROPERTIES
//
// THE STRUCTURE CONTAINS FILE NAMES ONLY. OPENING, PARSING AND VALIDATION ARE
// PERFORMED BY MeshIO.
// ================================

#include <string>

namespace cbs
{
    struct CaseFiles
    {
        std::string case_name;

        std::string par;
        std::string plt;
        std::string bco;
        std::string var;
        std::string material;
        std::string matprop;

        explicit CaseFiles(const std::string& name)
            : case_name(name),
              par(name + ".par"),
              plt(name + ".plt"),
              bco(name + ".bco"),
              var(name + ".var"),
              material(name + ".material"),
              matprop(name + ".matprop")
        {
        }
    };
}
