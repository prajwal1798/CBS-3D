#pragma once

// ================================
// CBS3D
//
// POST-PROCESSING, TERMINAL MONITORING AND SOLUTION-OUTPUT CONTROL.
//
// THE MODULE PROVIDES:
//
//     1. PROGRAM BANNER AND RUN SUMMARY.
//     2. STAGE-BY-STAGE TERMINAL MESSAGES.
//     3. PER-ITERATION RESIDUAL CSV OUTPUT.
//     4. VTU SOLUTION FILES FOR ParaView.
//     5. A PVD COLLECTION FILE FOR TIME-DEPENDENT VISUALISATION.
//     6. CONSOLE PROGRESS, ELAPSED TIME AND ESTIMATED TIME REMAINING.
//     7. OPTIONAL LAUNCH OF THE LIVE RESIDUAL PLOTTING SCRIPT.
//
// THE SOLVER STORES MESH INDICES USING ONE-BASED NUMBERING. VTU CONNECTIVITY IS
// WRITTEN WITH ZERO-BASED NUMBERING, AS REQUIRED BY THE VTK XML FORMAT.
//
// THE OUTPUT ROUTINES PRESERVE THE PHYSICAL DOMAINS OF THE CHT PROBLEM:
//
//     PRESSURE     WRITTEN ONLY ON FLUID-CONNECTED NODES
//     VELOCITY     WRITTEN ONLY ON FLUID-ONLY FLOW NODES
//     TEMPERATURE  WRITTEN ON THE COMPLETE FLUID-SOLID THERMAL DOMAIN
//
// BOUNDARY TRIANGLES ARE INCLUDED AS SEPARATE VTK CELLS SO THAT MATERIAL AND
// BOUNDARY-CONDITION IDENTIFIERS CAN BE INSPECTED DIRECTLY IN ParaView.
// ================================

#include "cbs/core/Types.hpp"
#include "cbs/core/CBSStateSI.hpp"

#include <string>

namespace cbs
{
    class Post
    {
    public:
        // PRINTS THE PROGRAM TITLE AND SOLVER CAPABILITIES.
        static void printBanner();

        // PRINTS THE MESH, NUMERICAL CONTROLS AND OUTPUT CONFIGURATION.
        static void printRunSummary(
            const CBSStateSI& s,
            const std::string& case_name);

        // PRINTS THE START OF ONE PREPROCESSING OR SOLUTION STAGE.
        static void printStage(
            const std::string& stage,
            const std::string& detail = std::string{});

        // PRINTS SUCCESSFUL COMPLETION OF ONE STAGE.
        static void printStageDone(
            const std::string& stage,
            const std::string& detail = std::string{});

        // CREATES OUTPUT DIRECTORIES, RESIDUAL FILES AND THE INITIAL SOLUTION
        // OUTPUT BEFORE THE CBS ITERATION LOOP BEGINS.
        static void initialiseRunOutputs(
            CBSStateSI& s,
            const std::string& case_name);

        // APPENDS ONE CBS-ITERATION ROW TO THE RESIDUAL CSV FILE.
        static void writeResidualRow(
            const CBSStateSI& s,
            const std::string& case_name,
            Int iitime);

        // RETURNS TRUE WHEN A VTU FILE IS REQUIRED AT THE CURRENT ITERATION.
        static bool shouldWriteVTU(
            CBSStateSI& s,
            Int iitime);

        // WRITES ONE VTU SOLUTION AND UPDATES THE PVD TIME COLLECTION.
        static void writeSolution(
            CBSStateSI& s,
            const std::string& case_name,
            Int iitime);

        // WRITES ONE VTK XML UNSTRUCTURED-GRID SOLUTION FILE.
        static void writeVTU(
            const CBSStateSI& s,
            const std::string& case_name,
            Int iitime);

        // WRITES THE ParaView TIME-SERIES COLLECTION FILE.
        static void writePVD(
            const CBSStateSI& s,
            const std::string& case_name);

        // PRINTS THE CURRENT CBS ITERATION, RESIDUALS AND TIMING INFORMATION.
        static void printProgressLine(
            const CBSStateSI& s,
            Int iitime,
            bool force_newline);

        // PRINTS THE FINAL STOPPING REASON AND CONVERGENCE SUMMARY.
        static void printFinalSummary(
            const CBSStateSI& s,
            Int last_iteration,
            const std::string& stop_reason);

    private:
        // LAUNCHES THE OPTIONAL EXTERNAL PYTHON RESIDUAL MONITOR.
        static void launchLiveResidualPlotterIfRequested(
            const CBSStateSI& s,
            const std::string& case_name);
    };
}
