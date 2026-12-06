// ================================
// CBS3D
//
// POST-PROCESSING, TERMINAL MONITORING AND SOLUTION-OUTPUT CONTROL.
//
// THE TERMINAL OUTPUT IS INTENTIONALLY ASCII-ONLY FOR RELIABLE USE IN WINDOWS
// CONSOLES, MSYS/UCRT64 TERMINALS, SSH SESSIONS AND HPC BATCH LOGS.
//
// THE MODULE WRITES:
//
//     RESIDUAL CSV FILES
//     VTU UNSTRUCTURED-GRID SOLUTION FILES
//     PVD TIME-SERIES COLLECTION FILES
//
// IT ALSO PROVIDES THE CONSOLE PROGRESS DISPLAY AND THE OPTIONAL LIVE RESIDUAL
// PLOTTING HOOK.
// ================================

#include "cbs/io/Post.hpp"

#include "cbs/solver/Convergence.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace cbs
{
    namespace
    {
        namespace fs = std::filesystem;
        using Clock = std::chrono::steady_clock;

        Clock::time_point run_wall_clock_start = Clock::now();

        constexpr Int panel_width = 96;
        constexpr Int label_width = 28;

        constexpr const char* reset   = "\033[0m";
        constexpr const char* dim     = "\033[2m";
        constexpr const char* bold    = "\033[1m";
        constexpr const char* cyan    = "\033[36m";
        constexpr const char* green   = "\033[32m";
        constexpr const char* yellow  = "\033[33m";
        constexpr const char* magenta = "\033[35m";
        constexpr const char* red     = "\033[31m";
        constexpr const char* blue    = "\033[34m";

        // RETURNS THE ROOT DIRECTORY USED BY ALL SOLVER OUTPUT.
        fs::path output_root()
        {
            return fs::path("output");
        }

        // RETURNS THE CASE-SPECIFIC OUTPUT DIRECTORY:
        //
        //     output/<case_name>
        fs::path case_output_dir(const std::string& case_name)
        {
            return output_root() / case_name;
        }

        // RETURNS THE RESIDUAL CSV FILE PATH.
        fs::path residual_file_path(const std::string& case_name)
        {
            return case_output_dir(case_name) / (case_name + "_residuals.csv");
        }

        // RETURNS THE ParaView COLLECTION-FILE PATH.
        fs::path pvd_file_path(const std::string& case_name)
        {
            return case_output_dir(case_name) / (case_name + ".pvd");
        }

        // CONVERTS THE ITERATION NUMBER TO A FIXED-WIDTH SOLUTION TAG:
        //
        //     step_00000042
        std::string step_tag(const Int iitime)
        {
            std::ostringstream oss;
            oss << "step_" << std::setw(8) << std::setfill('0') << iitime;
            return oss.str();
        }

        // RETURNS THE VTU FILE NAME FOR ONE CBS ITERATION.
        std::string vtu_file_name(
            const std::string& case_name,
            const Int iitime)
        {
            return case_name + "_" + step_tag(iitime) + ".vtu";
        }

        // RETURNS THE FULL PATH OF ONE VTU SOLUTION FILE.
        fs::path vtu_file_path(
            const std::string& case_name,
            const Int iitime)
        {
            return case_output_dir(case_name) / vtu_file_name(case_name, iitime);
        }

        // CREATES THE CASE OUTPUT DIRECTORY WHEN IT DOES NOT ALREADY EXIST.
        void ensure_output_directory(const std::string& case_name)
        {
            fs::create_directories(case_output_dir(case_name));
        }

        // REPLACES NaN OR INFINITE OUTPUT VALUES BY ZERO SO THAT CSV AND VTK
        // FILES REMAIN READABLE.
        Real safe_value(const Real value)
        {
            return std::isfinite(value) ? value : 0.0;
        }

        // FORMATS ONE SCALAR IN SCIENTIFIC NOTATION FOR TERMINAL OUTPUT.
        std::string sci(const Real value, const Int precision = 2)
        {
            std::ostringstream oss;
            oss << std::scientific << std::setprecision(precision) << safe_value(value);
            return oss.str();
        }

        // CONVERTS AN INTEGER CONTROL FLAG TO ON OR OFF.
        std::string on_off(const Int flag)
        {
            return flag > 0 ? "ON" : "OFF";
        }

        // RETURNS A READABLE NAME FOR THE SELECTED PRESSURE SOLVER.
        std::string pressure_solver_name(const Int solver_opt)
        {
            if (solver_opt == 1)
            {
                return "Conjugate Gradient";
            }

            if (solver_opt == 3)
            {
                return "PETSc KSP + AMG";
            }

            return "Unknown";
        }

        // RETURNS A READABLE NAME FOR THE SELECTED CBS FORMULATION.
        std::string scheme_name(const Int cbs_scheme)
        {
            if (cbs_scheme == 1)
            {
                return "Semi-Implicit CBS";
            }

            if (cbs_scheme == 0)
            {
                return "Fully Explicit CBS";
            }

            return "Unknown";
        }

        // RETURNS THE ELAPSED WALL-CLOCK TIME SINCE OUTPUT INITIALISATION.
        Real elapsed_wall_seconds()
        {
            return std::chrono::duration<Real>(Clock::now() - run_wall_clock_start).count();
        }

        // FORMATS ELAPSED TIME AS SECONDS, MINUTES OR HOURS.
        std::string format_seconds(const Real seconds)
        {
            std::ostringstream oss;

            if (seconds < 60.0)
            {
                oss << std::fixed << std::setprecision(1) << seconds << "s";
                return oss.str();
            }

            const auto total = static_cast<long long>(seconds);
            const long long h = total / 3600;
            const long long m = (total % 3600) / 60;
            const long long s = total % 60;

            if (h > 0)
            {
                oss << h << "h " << m << "m " << s << "s";
            }
            else
            {
                oss << m << "m " << s << "s";
            }

            return oss.str();
        }

        // CONVERTS A COMPLETION FRACTION IN [0,1] TO A PERCENTAGE STRING.
        std::string percent_string(const Real fraction)
        {
            std::ostringstream oss;
            oss << std::fixed << std::setprecision(1)
                << 100.0 * std::clamp(fraction, 0.0, 1.0)
                << "%";
            return oss.str();
        }

        // BUILDS THE FIXED-WIDTH ASCII PROGRESS BAR USED BY THE TERMINAL
        // MONITOR.
        std::string progress_bar(
            const Real fraction,
            const Int width)
        {
            const Real f = std::clamp(fraction, 0.0, 1.0);
            const Int filled =
                static_cast<Int>(std::round(f * static_cast<Real>(width)));

            std::string bar;
            bar.reserve(static_cast<std::size_t>(width));

            for (Int i = 0; i < width; ++i)
            {
                if (i < filled)
                {
                    bar.push_back('#');
                }
                else if (i == filled && filled < width)
                {
                    bar.push_back('>');
                }
                else
                {
                    bar.push_back('-');
                }
            }

            return bar;
        }

        // SELECTS ONE FRAME OF THE ASCII PROGRESS SPINNER.
        const char* spinner(const Int iitime)
        {
            static constexpr std::array<const char*, 4> frames =
            {
                "|", "/", "-", "\\"
            };

            return frames[static_cast<std::size_t>(iitime) % frames.size()];
        }

        // SHORTENS TEXT TO THE AVAILABLE PANEL WIDTH.
        std::string clip(
            const std::string& input,
            const std::size_t max_len)
        {
            if (input.size() <= max_len)
            {
                return input;
            }

            if (max_len <= 3)
            {
                return input.substr(0, max_len);
            }

            return input.substr(0, max_len - 3) + "...";
        }

        // PADS ONE TEXT FIELD TO A FIXED TERMINAL WIDTH.
        std::string pad_right(
            const std::string& input,
            const std::size_t width)
        {
            const std::string clipped = clip(input, width);

            if (clipped.size() >= width)
            {
                return clipped;
            }

            return clipped + std::string(width - clipped.size(), ' ');
        }

        // PRINTS ONE HORIZONTAL PANEL BORDER.
        void hr(const char* colour = cyan)
        {
            std::cout
                << colour
                << "+"
                << std::string(panel_width - 2, '-')
                << "+"
                << reset
                << "\n";
        }

        // PRINTS THE LOWER PANEL BORDER.
        void footer(const char* colour = cyan)
        {
            hr(colour);
        }

        // PRINTS AN INTERNAL PANEL SEPARATOR.
        void separator_row(const char* colour = cyan)
        {
            std::cout
                << colour
                << "+"
                << std::string(panel_width - 2, '-')
                << "+"
                << reset
                << "\n";
        }

        // PRINTS ONE CENTRED ROW INSIDE THE TERMINAL PANEL.
        void centre_row(
            const std::string& text,
            const char* colour = cyan)
        {
            const std::size_t inner = static_cast<std::size_t>(panel_width - 2);
            const std::string clipped = clip(text, inner);
            const std::size_t left =
                (inner > clipped.size()) ? (inner - clipped.size()) / 2 : 0;
            const std::size_t right = inner - left - clipped.size();

            std::cout
                << cyan << "|" << reset
                << colour
                << std::string(left, ' ')
                << clipped
                << std::string(right, ' ')
                << reset
                << cyan << "|" << reset
                << "\n";
        }

        // PRINTS ONE LABELLED VALUE INSIDE THE TERMINAL PANEL.
        void key_value_row(
            const std::string& key,
            const std::string& value,
            const char* key_colour = dim)
        {
            const std::size_t inner = static_cast<std::size_t>(panel_width - 2);
            const std::string prefix =
                "  " + pad_right(key, label_width) + " ";

            const std::size_t available_value_width =
                inner > prefix.size() ? inner - prefix.size() : 0;

            const std::string clipped_value =
                clip(value, available_value_width);

            std::cout
                << cyan << "|" << reset
                << key_colour << prefix << reset
                << clipped_value
                << std::string(
                    available_value_width > clipped_value.size()
                        ? available_value_width - clipped_value.size()
                        : 0,
                    ' ')
                << cyan << "|" << reset
                << "\n";
        }

        // QUOTES ONE PATH BEFORE IT IS PASSED TO AN EXTERNAL SHELL COMMAND.
        std::string quote_path_for_command(const fs::path& p)
        {
            std::ostringstream oss;
            oss << '"' << p.string() << '"';
            return oss.str();
        }

        // BUILDS A DIAGNOSTIC BOUNDARY-CONDITION IDENTIFIER FOR EVERY NODE.
        //
        // WHEN A NODE BELONGS TO SEVERAL BOUNDARY FACES, THE IDENTIFIER FROM
        // THE LAST VISITED FACE IS RETAINED. THIS ARRAY IS INTENDED ONLY FOR
        // ParaView DEBUGGING AND NOT FOR NUMERICAL BOUNDARY ENFORCEMENT.
        std::vector<Int> build_node_bc_debug(const CBSStateSI& s)
        {
            std::vector<Int> node_bc(static_cast<std::size_t>(s.cfg.npoin + 1), 0);

            for (Int ib = 1; ib <= s.cfg.nboun; ++ib)
            {
                const Int bc = s.iside(s.cfg.bsid, ib);

                for (Int in = 1; in <= s.cfg.nsidp; ++in)
                {
                    const Int ip = s.iside(in, ib);

                    if (ip >= 1 && ip <= s.cfg.npoin)
                    {
                        node_bc[static_cast<std::size_t>(ip)] = bc;
                    }
                }
            }

            return node_bc;
        }

        // NODAL MATERIAL-DOMAIN CLASSIFICATION USED WHEN WRITING PHYSICAL
        // FIELDS TO VTU.
        struct NodePhysicsMasks
        {
            std::vector<char> touches_fluid;
            std::vector<char> touches_solid;
            std::vector<char> pressure_active;
            std::vector<char> velocity_active;
            std::vector<char> thermal_active;
            std::vector<Int> node_domain_kind;
        };

        // BUILDS NODAL fluid/solid CONNECTIVITY MASKS.
        //
        // DOMAIN CODES WRITTEN TO ParaView:
        //
        //     0  orphan/unclassified NODE
        //     1  FLUID-ONLY NODE
        //     2  SOLID-ONLY NODE
        //     3  CONFORMAL FLUID-SOLID INTERFACE NODE
        //
        // FIELD ACTIVITY:
        //
        //     pressure_active = TOUCHES FLUID
        //
        //     velocity_active = TOUCHES FLUID AND DOES NOT TOUCH SOLID
        //
        //     thermal_active  = TOUCHES FLUID OR SOLID
        NodePhysicsMasks build_node_physics_masks(const CBSStateSI& s)
        {
            NodePhysicsMasks masks;
            const std::size_t n = static_cast<std::size_t>(s.cfg.npoin + 1);

            masks.touches_fluid.assign(n, 0);
            masks.touches_solid.assign(n, 0);
            masks.pressure_active.assign(n, 0);
            masks.velocity_active.assign(n, 0);
            masks.thermal_active.assign(n, 0);
            masks.node_domain_kind.assign(n, 0);

            for (Int ie = 1; ie <= s.cfg.nelem; ++ie)
            {
                const bool fluid_element = (s.mat_elem(ie) == 0);

                for (Int in = 1; in <= s.cfg.nep; ++in)
                {
                    const Int ip = s.intma(in, ie);

                    if (ip < 1 || ip > s.cfg.npoin)
                    {
                        throw std::runtime_error(
                            "Post::writeVTU - element connectivity node out of range");
                    }

                    if (fluid_element)
                    {
                        masks.touches_fluid[static_cast<std::size_t>(ip)] = 1;
                    }
                    else
                    {
                        masks.touches_solid[static_cast<std::size_t>(ip)] = 1;
                    }
                }
            }

            for (Int ip = 1; ip <= s.cfg.npoin; ++ip)
            {
                const bool fluid =
                    masks.touches_fluid[static_cast<std::size_t>(ip)] != 0;
                const bool solid =
                    masks.touches_solid[static_cast<std::size_t>(ip)] != 0;

                masks.pressure_active[static_cast<std::size_t>(ip)] =
                    fluid ? 1 : 0;

                masks.velocity_active[static_cast<std::size_t>(ip)] =
                    (fluid && !solid) ? 1 : 0;

                masks.thermal_active[static_cast<std::size_t>(ip)] =
                    (fluid || solid) ? 1 : 0;

                if (fluid && solid)
                {
                    masks.node_domain_kind[static_cast<std::size_t>(ip)] = 3;
                }
                else if (fluid)
                {
                    masks.node_domain_kind[static_cast<std::size_t>(ip)] = 1;
                }
                else if (solid)
                {
                    masks.node_domain_kind[static_cast<std::size_t>(ip)] = 2;
                }
                else
                {
                    masks.node_domain_kind[static_cast<std::size_t>(ip)] = 0;
                }
            }

            return masks;
        }

        // TESTS WHETHER PRESSURE IS PHYSICALLY ACTIVE AT ONE NODE.
        bool pressure_active_node(
            const NodePhysicsMasks& masks,
            const Int ip)
        {
            return masks.pressure_active[static_cast<std::size_t>(ip)] != 0;
        }

        // TESTS WHETHER VELOCITY IS PHYSICALLY ACTIVE AT ONE NODE.
        bool velocity_active_node(
            const NodePhysicsMasks& masks,
            const Int ip)
        {
            return masks.velocity_active[static_cast<std::size_t>(ip)] != 0;
        }

        // CREATES THE RESIDUAL CSV FILE AND WRITES ITS COLUMN NAMES.
        //
        // THE FILE CONTAINS RELATIVE, FIELD-NORM AND absolute/RHS-scale
        // RESIDUALS FOR VELOCITY, PRESSURE AND TEMPERATURE, FOLLOWED BY THE
        // PRESSURE CG CONVERGENCE DATA.
        void write_residual_header(const std::string& case_name)
        {
            std::ofstream out(residual_file_path(case_name), std::ios::trunc);

            if (!out)
            {
                throw std::runtime_error(
                    "Post::initialiseRunOutputs - cannot open residual CSV file");
            }

            out
                << "iteration,"
                << "time,"
                << "dt,"
                << "u_rel,u_norm,u_abs,"
                << "v_rel,v_norm,v_abs,"
                << "w_rel,w_norm,w_abs,"
                << "p_rel,p_norm,p_abs,"
                << "T_rel,T_norm,T_abs,"
                << "velocity_rel_max,"
                << "cg_iterations,"
                << "cg_initial_l2,"
                << "cg_final_l2,"
                << "cg_relative_l2,"
                << "cg_max_abs\n";
        }

        // RETURNS TRUE WHEN THE ITERATION-BASED VTU OUTPUT INTERVAL HAS BEEN
        // REACHED.
        bool write_by_iteration(
            const CBSStateSI& s,
            const Int iitime)
        {
            return s.cfg.vtu_output_every_iterations > 0 &&
                   (iitime % s.cfg.vtu_output_every_iterations == 0);
        }

        // RETURNS TRUE WHEN THE TRANSIENT SIMULATED-TIME OUTPUT INTERVAL HAS
        // BEEN REACHED.
        //
        // next_vtu_output_time IS ADVANCED BEYOND THE CURRENT PHYSICAL TIME SO
        // THAT LARGE TIME STEPS DO NOT REPEATEDLY TRIGGER THE SAME INTERVAL.
        bool write_by_simulated_time(
            CBSStateSI& s,
            const Int iitime)
        {
            if (s.cfg.transient_on < 1 ||
                s.cfg.vtu_output_every_sim_time <= 0.0)
            {
                return false;
            }

            if (iitime == 0)
            {
                s.next_vtu_output_time = s.cfg.vtu_output_every_sim_time;
                return true;
            }

            if (s.cfg.rtime + 1.0e-14 < s.next_vtu_output_time)
            {
                return false;
            }

            while (s.next_vtu_output_time <= s.cfg.rtime + 1.0e-14)
            {
                s.next_vtu_output_time += s.cfg.vtu_output_every_sim_time;
            }

            return true;
        }
    }

    // ================================
    // PRINTS THE SOLVER TITLE AND THE PRINCIPAL CAPABILITIES OF THE CURRENT
    // EXECUTABLE.
    // ================================
    void Post::printBanner()
    {
        std::cout << "\n";
        std::cout << bold << cyan;
        std::cout << "     ____ ____ ____ _____ ____\n";
        std::cout << "    / ___| __ ) ___|___ /|  _ \\\n";
        std::cout << "   | |   |  _ \\___ \\ |_ \\| | | |\n";
        std::cout << "   | |___| |_) |__) |__) | |_| |\n";
        std::cout << "    \\____|____/____/____/|____/\n";
        std::cout << reset << "\n";

        hr();
        centre_row("CBS3D - Semi-Implicit Characteristic-Based Split Solver", bold);
        separator_row();
        centre_row("3D tetrahedral incompressible flow | optional conjugate heat transfer", reset);
        centre_row("VTU/PVD output | residual CSV | live residual plot hook", reset);
        footer();
        std::cout << "\n";
    }

    // ================================
    // PRINTS THE NUMERICAL AND OUTPUT CONFIGURATION BEFORE THE CBS LOOP STARTS.
    //
    // REPORTED INFORMATION INCLUDES MESH SIZE, CBS FORMULATION, PRESSURE
    // SOLVER, TRANSIENT AND ENERGY CONTROLS, OUTPUT INTERVALS AND TARGET NUMBER
    // OF CBS ITERATIONS.
    // ================================
    void Post::printRunSummary(
        const CBSStateSI& s,
        const std::string& case_name)
    {
        hr(magenta);
        centre_row("RUN DASHBOARD", bold);
        separator_row(magenta);

        key_value_row("Case", case_name);
        key_value_row(
            "Mesh",
            std::to_string(s.cfg.nelem) + " tets | "
            + std::to_string(s.cfg.npoin) + " nodes | "
            + std::to_string(s.cfg.nboun) + " boundary faces");
        key_value_row("Pressure solver", pressure_solver_name(s.cfg.solver_opt));
        key_value_row("CBS scheme", scheme_name(s.cfg.cbs_scheme));
        key_value_row("Transient mode", on_off(s.cfg.transient_on));
        key_value_row("Energy equation", on_off(s.cfg.temp_calc));
        key_value_row(
            "Material mode",
            s.cfg.material_properties_enabled > 0
                ? "material files required"
                : "flow-only all-fluid default");
        key_value_row(
            "Residual CSV",
            on_off(s.cfg.residual_log_enabled) + std::string(" | every ")
            + std::to_string(s.cfg.residual_log_every) + " iter");
        key_value_row(
            "Console monitor",
            "every " + std::to_string(s.cfg.console_log_every) + " iter");
        key_value_row(
            "VTU/PVD output",
            on_off(s.cfg.vtu_output_enabled) + std::string(" | every ")
            + std::to_string(s.cfg.vtu_output_every_iterations) + " iter");
        key_value_row("Live plotter", on_off(s.cfg.live_residual_plot));
        key_value_row("Target", std::to_string(s.cfg.ntime) + " iterations");
        footer(magenta);

        std::cout
            << dim
            << "  Residual legend: RelU/RelV/RelW/RelP/RelT are convergence residuals, not field values.\n\n"
            << reset;
    }

    // ================================
    // PRINTS THE BEGINNING OF ONE INPUT, PREPROCESSING OR SOLVER STAGE.
    // ================================
    void Post::printStage(
        const std::string& stage,
        const std::string& detail)
    {
        std::cout
            << "  " << blue << "[..]" << reset << " "
            << bold << pad_right(stage, 30) << reset;

        if (!detail.empty())
        {
            std::cout << dim << detail << reset;
        }

        std::cout << "\n";
    }

    // ================================
    // PRINTS SUCCESSFUL COMPLETION OF ONE STAGE.
    // ================================
    void Post::printStageDone(
        const std::string& stage,
        const std::string& detail)
    {
        std::cout
            << "  " << green << "[OK]" << reset << " "
            << bold << pad_right(stage, 30) << reset;

        if (!detail.empty())
        {
            std::cout << green << detail << reset;
        }

        std::cout << "\n";
    }

    // ================================
    // INITIALISES ALL RUN-TIME OUTPUT.
    //
    // THE ROUTINE:
    //
    //     1. RESETS THE WALL-CLOCK TIMER;
    //     2. CREATES THE CASE OUTPUT DIRECTORY;
    //     3. CLEARS THE VTU/PVD OUTPUT HISTORY;
    //     4. CREATES THE RESIDUAL CSV FILE WHEN ENABLED;
    //     5. WRITES THE INITIAL SOLUTION AT CBS ITERATION ZERO;
    //     6. LAUNCHES THE OPTIONAL LIVE RESIDUAL MONITOR.
    // ================================
    void Post::initialiseRunOutputs(
        CBSStateSI& s,
        const std::string& case_name)
    {
        run_wall_clock_start = Clock::now();

        ensure_output_directory(case_name);

        s.output_iterations.clear();
        s.output_times.clear();
        s.next_vtu_output_time = s.cfg.vtu_output_every_sim_time;

        if (s.cfg.residual_log_enabled > 0)
        {
            write_residual_header(case_name);
        }

        if (s.cfg.vtu_output_enabled > 0)
        {
            writeSolution(s, case_name, 0);
        }

        launchLiveResidualPlotterIfRequested(s, case_name);
    }

    // ================================
    // APPENDS ONE RESIDUAL RECORD TO THE CASE CSV FILE.
    //
    // THE ROW CONTAINS:
    //
    //     ITERATION, PHYSICAL TIME AND TIME STEP
    //     u, v AND w RESIDUAL TRIPLETS
    //     PRESSURE RESIDUAL TRIPLET
    //     TEMPERATURE RESIDUAL TRIPLET
    //     MAXIMUM RELATIVE VELOCITY RESIDUAL
    //     PRESSURE CG ITERATIONS AND RESIDUAL MEASURES
    // ================================
    void Post::writeResidualRow(
        const CBSStateSI& s,
        const std::string& case_name,
        const Int iitime)
    {
        if (s.cfg.residual_log_enabled < 1)
        {
            return;
        }

        if (s.cfg.residual_log_every > 1 &&
            (iitime % s.cfg.residual_log_every) != 0)
        {
            return;
        }

        std::ofstream out(residual_file_path(case_name), std::ios::app);

        if (!out)
        {
            throw std::runtime_error(
                "Post::writeResidualRow - cannot open residual CSV file");
        }

        out << std::setprecision(16)
            << iitime << ','
            << safe_value(s.cfg.rtime) << ','
            << safe_value(s.cfg.dtreal) << ','
            << safe_value(s.hb[0]) << ',' << safe_value(s.hb[1]) << ',' << safe_value(s.hb[2]) << ','
            << safe_value(s.hb[3]) << ',' << safe_value(s.hb[4]) << ',' << safe_value(s.hb[5]) << ','
            << safe_value(s.hb[6]) << ',' << safe_value(s.hb[7]) << ',' << safe_value(s.hb[8]) << ','
            << safe_value(s.hb[9]) << ',' << safe_value(s.hb[10]) << ',' << safe_value(s.hb[11]) << ','
            << safe_value(s.hb[12]) << ',' << safe_value(s.hb[13]) << ',' << safe_value(s.hb[14]) << ','
            << safe_value(Convergence::velocityResidual(s)) << ','
            << s.last_cg_iterations << ','
            << safe_value(s.last_cg_initial_l2) << ','
            << safe_value(s.last_cg_final_l2) << ','
            << safe_value(s.last_cg_relative_l2) << ','
            << safe_value(s.last_cg_max_abs)
            << '\n';
    }

    // ================================
    // TESTS WHETHER A VTU SOLUTION IS REQUIRED.
    //
    // OUTPUT MAY BE TRIGGERED BY:
    //
    //     1. ITERATION INTERVAL;
    //     2. TRANSIENT SIMULATED-TIME INTERVAL.
    //
    // THE INITIAL STATE AT ITERATION ZERO IS ALWAYS ELIGIBLE WHEN VTU OUTPUT
    // IS ENABLED.
    // ================================
    bool Post::shouldWriteVTU(
        CBSStateSI& s,
        const Int iitime)
    {
        if (s.cfg.vtu_output_enabled < 1)
        {
            return false;
        }

        if (iitime == 0)
        {
            return true;
        }

        return write_by_iteration(s, iitime) ||
               write_by_simulated_time(s, iitime);
    }

    // ================================
    // WRITES ONE VTU SOLUTION AND RECORDS IT IN THE PVD TIME-SERIES HISTORY.
    // ================================
    void Post::writeSolution(
        CBSStateSI& s,
        const std::string& case_name,
        const Int iitime)
    {
        if (s.cfg.vtu_output_enabled < 1)
        {
            return;
        }

        writeVTU(s, case_name, iitime);

        s.output_iterations.push_back(iitime);
        s.output_times.push_back(s.cfg.rtime);

        writePVD(s, case_name);
    }

    // ================================
    // WRITES ONE VTK XML UNSTRUCTURED-GRID FILE.
    //
    // MESH CELLS:
    //
    //     TETRAHEDRA          VTK CELL TYPE 10
    //     BOUNDARY TRIANGLES  VTK CELL TYPE 5
    //
    // INTERNAL MESH NUMBERING IS ONE-BASED. VTK CONNECTIVITY IS WRITTEN WITH
    // ZERO-BASED NODE INDICES.
    //
    // POINT DATA:
    //
    //     PRESSURE
    //     TEMPERATURE
    //     VELOCITY
    //     VELOCITY MAGNITUDE
    //     MATERIAL-DOMAIN MASKS
    //     OPTIONAL BOUNDARY-CONDITION DEBUG IDENTIFIER
    //
    // CELL DATA:
    //
    //     CELL KIND
    //     MATERIAL IDENTIFIER
    //     BOUNDARY-CONDITION IDENTIFIER
    //     PARENT TETRAHEDRAL ELEMENT
    // ================================
    void Post::writeVTU(
        const CBSStateSI& s,
        const std::string& case_name,
        const Int iitime)
    {
        ensure_output_directory(case_name);

        std::ofstream out(vtu_file_path(case_name, iitime), std::ios::trunc);

        if (!out)
        {
            throw std::runtime_error("Post::writeVTU - cannot open VTU file");
        }

        const Int total_cells = s.cfg.nelem + s.cfg.nboun;
        const std::vector<Int> node_bc =
            s.cfg.write_boundary_debug_arrays > 0
                ? build_node_bc_debug(s)
                : std::vector<Int>{};

        const NodePhysicsMasks masks = build_node_physics_masks(s);

        out << std::setprecision(16);
        out << "<?xml version=\"1.0\"?>\n";
        out << "<VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\">\n";
        out << "  <UnstructuredGrid>\n";
        out << "    <Piece NumberOfPoints=\"" << s.cfg.npoin
            << "\" NumberOfCells=\"" << total_cells << "\">\n";

        out << "      <Points>\n";
        out << "        <DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">\n";
        for (Int ip = 1; ip <= s.cfg.npoin; ++ip)
        {
            out << "          "
                << s.coord(1, ip) << ' '
                << s.coord(2, ip) << ' '
                << s.coord(3, ip) << '\n';
        }
        out << "        </DataArray>\n";
        out << "      </Points>\n";

        out << "      <Cells>\n";

        out << "        <DataArray type=\"Int32\" Name=\"connectivity\" format=\"ascii\">\n";
        for (Int ie = 1; ie <= s.cfg.nelem; ++ie)
        {
            out << "          "
                << s.intma(1, ie) - 1 << ' '
                << s.intma(2, ie) - 1 << ' '
                << s.intma(3, ie) - 1 << ' '
                << s.intma(4, ie) - 1 << '\n';
        }

        for (Int ib = 1; ib <= s.cfg.nboun; ++ib)
        {
            out << "          "
                << s.iside(1, ib) - 1 << ' '
                << s.iside(2, ib) - 1 << ' '
                << s.iside(3, ib) - 1 << '\n';
        }
        out << "        </DataArray>\n";

        out << "        <DataArray type=\"Int32\" Name=\"offsets\" format=\"ascii\">\n";
        Int offset = 0;

        for (Int ie = 1; ie <= s.cfg.nelem; ++ie)
        {
            offset += 4;
            out << "          " << offset << '\n';
        }

        for (Int ib = 1; ib <= s.cfg.nboun; ++ib)
        {
            offset += 3;
            out << "          " << offset << '\n';
        }
        out << "        </DataArray>\n";

        out << "        <DataArray type=\"UInt8\" Name=\"types\" format=\"ascii\">\n";
        for (Int ie = 1; ie <= s.cfg.nelem; ++ie)
        {
            out << "          10\n";
        }

        for (Int ib = 1; ib <= s.cfg.nboun; ++ib)
        {
            out << "          5\n";
        }
        out << "        </DataArray>\n";

        out << "      </Cells>\n";

        out << "      <PointData Scalars=\"temperature\" Vectors=\"velocity\">\n";

        out << "        <DataArray type=\"Float64\" Name=\"pressure\" NumberOfComponents=\"1\" format=\"ascii\">\n";
        for (Int ip = 1; ip <= s.cfg.npoin; ++ip)
        {
            const Real pressure =
                pressure_active_node(masks, ip)
                    ? safe_value(s.pres(ip))
                    : 0.0;

            out << "          " << pressure << '\n';
        }
        out << "        </DataArray>\n";

        out << "        <DataArray type=\"Float64\" Name=\"temperature\" NumberOfComponents=\"1\" format=\"ascii\">\n";
        for (Int ip = 1; ip <= s.cfg.npoin; ++ip)
        {
            out << "          " << safe_value(s.temperature(ip)) << '\n';
        }
        out << "        </DataArray>\n";

        out << "        <DataArray type=\"Float64\" Name=\"velocity\" NumberOfComponents=\"3\" format=\"ascii\">\n";
        for (Int ip = 1; ip <= s.cfg.npoin; ++ip)
        {
            if (velocity_active_node(masks, ip))
            {
                out << "          "
                    << safe_value(s.unkno(1, ip)) << ' '
                    << safe_value(s.unkno(2, ip)) << ' '
                    << safe_value(s.unkno(3, ip)) << '\n';
            }
            else
            {
                out << "          0 0 0\n";
            }
        }
        out << "        </DataArray>\n";

        out << "        <DataArray type=\"Float64\" Name=\"velocity_magnitude\" NumberOfComponents=\"1\" format=\"ascii\">\n";
        for (Int ip = 1; ip <= s.cfg.npoin; ++ip)
        {
            const Real velocity_magnitude =
                velocity_active_node(masks, ip)
                    ? safe_value(s.velocity(ip))
                    : 0.0;

            out << "          " << velocity_magnitude << '\n';
        }
        out << "        </DataArray>\n";

        out << "        <DataArray type=\"Int32\" Name=\"node_domain_kind\" NumberOfComponents=\"1\" format=\"ascii\">\n";
        for (Int ip = 1; ip <= s.cfg.npoin; ++ip)
        {
            out << "          " << masks.node_domain_kind[static_cast<std::size_t>(ip)] << '\n';
        }
        out << "        </DataArray>\n";

        out << "        <DataArray type=\"Int32\" Name=\"pressure_active\" NumberOfComponents=\"1\" format=\"ascii\">\n";
        for (Int ip = 1; ip <= s.cfg.npoin; ++ip)
        {
            out << "          " << static_cast<Int>(masks.pressure_active[static_cast<std::size_t>(ip)]) << '\n';
        }
        out << "        </DataArray>\n";

        out << "        <DataArray type=\"Int32\" Name=\"velocity_active\" NumberOfComponents=\"1\" format=\"ascii\">\n";
        for (Int ip = 1; ip <= s.cfg.npoin; ++ip)
        {
            out << "          " << static_cast<Int>(masks.velocity_active[static_cast<std::size_t>(ip)]) << '\n';
        }
        out << "        </DataArray>\n";

        out << "        <DataArray type=\"Int32\" Name=\"thermal_active\" NumberOfComponents=\"1\" format=\"ascii\">\n";
        for (Int ip = 1; ip <= s.cfg.npoin; ++ip)
        {
            out << "          " << static_cast<Int>(masks.thermal_active[static_cast<std::size_t>(ip)]) << '\n';
        }
        out << "        </DataArray>\n";

        if (s.cfg.write_boundary_debug_arrays > 0)
        {
            out << "        <DataArray type=\"Int32\" Name=\"node_bc_id_debug\" NumberOfComponents=\"1\" format=\"ascii\">\n";
            for (Int ip = 1; ip <= s.cfg.npoin; ++ip)
            {
                out << "          " << node_bc[static_cast<std::size_t>(ip)] << '\n';
            }
            out << "        </DataArray>\n";
        }

        out << "      </PointData>\n";

        out << "      <CellData Scalars=\"mat_id\">\n";

        out << "        <DataArray type=\"Int32\" Name=\"cell_kind\" NumberOfComponents=\"1\" format=\"ascii\">\n";
        for (Int ie = 1; ie <= s.cfg.nelem; ++ie)
        {
            out << "          1\n";
        }

        for (Int ib = 1; ib <= s.cfg.nboun; ++ib)
        {
            out << "          2\n";
        }
        out << "        </DataArray>\n";

        out << "        <DataArray type=\"Int32\" Name=\"mat_id\" NumberOfComponents=\"1\" format=\"ascii\">\n";
        for (Int ie = 1; ie <= s.cfg.nelem; ++ie)
        {
            out << "          " << s.mat_elem(ie) << '\n';
        }

        for (Int ib = 1; ib <= s.cfg.nboun; ++ib)
        {
            out << "          -1\n";
        }
        out << "        </DataArray>\n";

        out << "        <DataArray type=\"Int32\" Name=\"bc_id\" NumberOfComponents=\"1\" format=\"ascii\">\n";
        for (Int ie = 1; ie <= s.cfg.nelem; ++ie)
        {
            out << "          0\n";
        }

        for (Int ib = 1; ib <= s.cfg.nboun; ++ib)
        {
            out << "          " << s.iside(s.cfg.bsid, ib) << '\n';
        }
        out << "        </DataArray>\n";

        out << "        <DataArray type=\"Int32\" Name=\"parent_element\" NumberOfComponents=\"1\" format=\"ascii\">\n";
        for (Int ie = 1; ie <= s.cfg.nelem; ++ie)
        {
            out << "          " << ie << '\n';
        }

        for (Int ib = 1; ib <= s.cfg.nboun; ++ib)
        {
            out << "          " << s.iside(s.cfg.nsidpe, ib) << '\n';
        }
        out << "        </DataArray>\n";

        out << "      </CellData>\n";

        out << "    </Piece>\n";
        out << "  </UnstructuredGrid>\n";
        out << "</VTKFile>\n";
    }

    // ================================
    // REWRITES THE ParaView COLLECTION FILE FROM THE STORED OUTPUT HISTORY.
    //
    // EACH DataSet ENTRY ASSOCIATES:
    //
    //     PHYSICAL TIME <-> VTU FILE
    // ================================
    void Post::writePVD(
        const CBSStateSI& s,
        const std::string& case_name)
    {
        ensure_output_directory(case_name);

        if (s.output_iterations.size() != s.output_times.size())
        {
            throw std::runtime_error(
                "Post::writePVD - output history arrays are inconsistent");
        }

        std::ofstream out(pvd_file_path(case_name), std::ios::trunc);

        if (!out)
        {
            throw std::runtime_error("Post::writePVD - cannot open PVD file");
        }

        out << std::setprecision(16);
        out << "<?xml version=\"1.0\"?>\n";
        out << "<VTKFile type=\"Collection\" version=\"0.1\" byte_order=\"LittleEndian\">\n";
        out << "  <Collection>\n";

        for (std::size_t i = 0; i < s.output_iterations.size(); ++i)
        {
            out << "    <DataSet timestep=\""
                << s.output_times[i]
                << "\" group=\"\" part=\"0\" file=\""
                << vtu_file_name(case_name, s.output_iterations[i])
                << "\"/>\n";
        }

        out << "  </Collection>\n";
        out << "</VTKFile>\n";
    }

    // ================================
    // PRINTS ONE IN-PLACE CBS PROGRESS LINE.
    //
    // COMPLETION FRACTION:
    //
    //     f = ITERATION / requested_iterations
    //
    // ESTIMATED REMAINING WALL TIME:
    //
    //     ETA = ELAPSED * (1 - f) / f
    //
    // THE LINE ALSO REPORTS PHYSICAL TIME, dt, FIELD RESIDUALS, PRESSURE CG
    // ITERATIONS AND THE PRESSURE CG RELATIVE RESIDUAL.
    // ================================
    void Post::printProgressLine(
        const CBSStateSI& s,
        const Int iitime,
        const bool force_newline)
    {
        if (s.cfg.console_log_every < 1 && !force_newline)
        {
            return;
        }

        if (!force_newline &&
            iitime != 1 &&
            (iitime % s.cfg.console_log_every) != 0)
        {
            return;
        }

        constexpr Int bar_width = 34;

        const Real fraction =
            std::clamp(
                static_cast<Real>(iitime) /
                static_cast<Real>(std::max<Int>(s.cfg.ntime, 1)),
                0.0,
                1.0);

        const Real elapsed = elapsed_wall_seconds();
        const Real eta =
            (fraction > 1.0e-12)
                ? elapsed * (1.0 - fraction) / fraction
                : 0.0;

        std::cout
            << '\r'
            << "  " << magenta << spinner(iitime) << reset << " "
            << cyan << "[" << green << progress_bar(fraction, bar_width) << cyan << "]" << reset
            << " " << bold << std::setw(6) << percent_string(fraction) << reset
            << "  " << dim << "it" << reset << "=" << iitime << "/" << s.cfg.ntime
            << "  " << dim << "t" << reset << "=" << sci(s.cfg.rtime, 2)
            << "  " << dim << "dt" << reset << "=" << sci(s.cfg.dtreal, 2)
            << "  " << yellow << "RelU" << reset << "=" << sci(s.hb[0], 2)
            << "  " << yellow << "RelV" << reset << "=" << sci(s.hb[3], 2)
            << "  " << yellow << "RelW" << reset << "=" << sci(s.hb[6], 2)
            << "  " << yellow << "RelP" << reset << "=" << sci(s.hb[9], 2);

        if (s.cfg.temp_calc > 0)
        {
            std::cout << "  " << yellow << "RelT" << reset << "=" << sci(s.hb[12], 2);
        }

        std::cout
            << "  " << blue << "CG" << reset << "=" << s.last_cg_iterations
            << "  " << blue << "CGrel" << reset << "=" << sci(s.last_cg_relative_l2, 2)
            << "  " << dim << "elapsed" << reset << "=" << format_seconds(elapsed)
            << "  " << dim << "eta" << reset << "=" << format_seconds(eta)
            << "     "
            << std::flush;

        if (force_newline)
        {
            std::cout << "\n";
        }
    }

    // ================================
    // PRINTS THE FINAL STOPPING REASON, COMPLETED CBS ITERATION, PHYSICAL TIME,
    // WALL-CLOCK TIME, FIELD RESIDUALS AND LAST PRESSURE CG INFORMATION.
    // ================================
    void Post::printFinalSummary(
        const CBSStateSI& s,
        const Int last_iteration,
        const std::string& stop_reason)
    {
        std::cout << "\n";
        hr(green);
        centre_row("CBS3D RUN COMPLETE", bold);
        separator_row(green);

        key_value_row("Stop reason", stop_reason);
        key_value_row("Last iteration", std::to_string(last_iteration));
        key_value_row("Final physical time", sci(s.cfg.rtime, 6));
        key_value_row("Final dt", sci(s.cfg.dtreal, 6));
        key_value_row("Wall-clock elapsed", format_seconds(elapsed_wall_seconds()));
        key_value_row("Final RelU", sci(s.hb[0], 6));
        key_value_row("Final RelV", sci(s.hb[3], 6));
        key_value_row("Final RelW", sci(s.hb[6], 6));
        key_value_row("Final RelP", sci(s.hb[9], 6));

        if (s.cfg.temp_calc > 0)
        {
            key_value_row("Final RelT", sci(s.hb[12], 6));
        }

        key_value_row("Last CG iterations", std::to_string(s.last_cg_iterations));
        key_value_row("Last CG relative L2", sci(s.last_cg_relative_l2, 6));
        footer(green);
    }

    // ================================
    // LAUNCHES tools/live_residual_plot.py WHEN REQUESTED.
    //
    // THE PLOTTING PROCESS READS THE RESIDUAL CSV PRODUCED BY THE SOLVER.
    // FAILURE TO LAUNCH THE EXTERNAL PLOTTER IS REPORTED AS A WARNING AND DOES
    // NOT STOP THE NUMERICAL CALCULATION.
    // ================================
    void Post::launchLiveResidualPlotterIfRequested(
        const CBSStateSI& s,
        const std::string& case_name)
    {
        if (s.cfg.live_residual_plot < 1)
        {
            return;
        }

        if (s.cfg.residual_log_enabled < 1)
        {
            std::cout
                << "  " << red << "[!!]" << reset
                << " Live residual plotting requested, but residual logging is disabled.\n";
            return;
        }

        const fs::path script = fs::path("tools") / "live_residual_plot.py";
        const fs::path csv = residual_file_path(case_name);

        if (!fs::exists(script))
        {
            std::cout
                << "  " << yellow << "[!!]" << reset
                << " Live residual plotter requested, but "
                << script.string()
                << " was not found. Start it manually after copying the script.\n";
            return;
        }

#ifdef _WIN32
        const std::string command =
            "start \"CBS3D residuals\" python "
            + quote_path_for_command(script)
            + " "
            + quote_path_for_command(csv);
#else
        const std::string command =
            "python3 "
            + quote_path_for_command(script)
            + " "
            + quote_path_for_command(csv)
            + " >/dev/null 2>&1 &";
#endif

        const int rc = std::system(command.c_str());

        if (rc != 0)
        {
            std::cout
                << "  " << yellow << "[!!]" << reset
                << " Live residual plotter launch returned code "
                << rc
                << ". The solver will continue.\n";
        }
        else
        {
            std::cout
                << "  " << green << "[OK]" << reset
                << " Live residual monitor launched.\n";
        }
    }
}
