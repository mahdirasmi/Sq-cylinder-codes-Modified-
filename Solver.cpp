#include "Solver.h"
#include "Vectors.h"
#include "Cylinder.h"
#include "Property.h"
#include "Grid.h"
#include <cmath>
#include <algorithm>
#include <iostream>
#include <fstream>
#include <iomanip>
#include <numeric>
#include <sstream>
#include <complex>
#include <functional>

using namespace std;

Solver::Solver(Grid &grid, Property &fuidprop, Vectors &vec_vec, Cylinder &cyl, double re)
    : Domain_grid(grid),
      fluid_property(fuidprop),
      field_vectors(vec_vec),
      Square_cylinder(cyl),
      initialdt(0.1), ReynoldsNumber(re)
{
}

double Solver::getinitialdt() const { return initialdt; }

/*****************  Boundary Condition  *****************/
void Solver::Boundary_condition(double dtt)
{

    int Nx = Domain_grid.getNx();
    int Ny = Domain_grid.getNy();

    double dt = dtt;
    double Un = fluid_property.getinlet_average();

    // Top & bottom boundaries are symmetry for u
    for (int i = 0; i <= Nx; ++i)
    {
        field_vectors.u[Ny - 1][i] = field_vectors.u[Ny - 2][i];
        field_vectors.u[0][i] = field_vectors.u[1][i];
    }

    // Inlet/outlet for u, inlet has a uniform profile and outlet is convective
    for (int j = 0; j < Ny; ++j)
    {
        field_vectors.u[j][0] = Un;

        field_vectors.u_next[j][Nx] = field_vectors.u[j][Nx] - (field_vectors.u[j][Nx] - field_vectors.u[j][Nx - 1]) * (Un * dt / Domain_grid.dx(Nx - 1));
    }

    // v inlet / outlet, inlet v=0 and outlet is convective
    for (int j = 0; j <= Ny; ++j)
    {
        field_vectors.v[j][0] = 0;

      
        double dx_avg = (Domain_grid.dx(Nx - 2) + Domain_grid.dx(Nx - 1)) / 2;
        field_vectors.v_next[j][Nx - 1] = field_vectors.v[j][Nx - 1] - (field_vectors.v[j][Nx - 1] - field_vectors.v[j][Nx - 2]) * (Un * dt / dx_avg);
    }

    // Top and Bottom boundaries for v are symmetry (dv/dn = 0)
    for (int i = 0; i < Nx; ++i)
    {
        field_vectors.v[0][i]  = 0;
        field_vectors.v[Ny][i] = 0;
    }

    // cylinder no-slip boundary — use face-specific masking
    for (int j = 1; j < Ny - 1; ++j)
    {
        for (int i = 1; i < Nx; ++i)
        {
            double xu = Domain_grid.getX(i);
            double yu = Domain_grid.getY(j);

            if (Square_cylinder.is_insideU(xu, yu, j, i))
            {
                field_vectors.u[j][i] = 0;
            }
        }
    }

    for (int j = 1; j < Ny; ++j)
    {
        for (int i = 1; i < Nx - 1; ++i)
        {
            double xv = Domain_grid.getX(i);
            double yv = Domain_grid.getY(j);

            if (Square_cylinder.is_insideV(xv, yv, j, i))
            {
                field_vectors.v[j][i] = 0;
            }
        }
    }
}

/***************** Interior Velocity Update *****************/
void Solver::Interrior_Velocity(double timestep)
{

    double dt = timestep;
    int Nx = Domain_grid.getNx();
    int Ny = Domain_grid.getNy();

    double rho = fluid_property.getrho();
    double mu  = fluid_property.getviscosity();

    // Adams-Bashforth weights: Forward Euler on first step, AB2 afterwards
    double ab1 = 1.5, ab2 = -0.5;
    if (step_count == 1) { ab1 = 1.0;  ab2 = 0.0; }

    /********** u predictor **********/
    for (int j = 1; j < Ny - 1; ++j)
    {
        for (int i = 1; i < Nx; ++i)
        {

            double xu = Domain_grid.getX(i);
            double yu = Domain_grid.getY(j);

            if (Square_cylinder.is_insideU(xu, yu, j, i))
            {
                field_vectors.uupp[j][i] = 0;
                field_vectors.u[j][i]    = 0;
                continue;
            }

            // cross velocities: clamp to zero if either contributing v-face is a wall
            double vn = (Square_cylinder.is_insideV(0, 0, j + 1, i - 1) || Square_cylinder.is_insideV(0, 0, j + 1, i)) ? 0.0
                      : 0.5 * (field_vectors.v[j + 1][i - 1] + field_vectors.v[j + 1][i]);

            double vs = (Square_cylinder.is_insideV(0, 0, j, i - 1) || Square_cylinder.is_insideV(0, 0, j, i)) ? 0.0
                      : 0.5 * (field_vectors.v[j][i - 1] + field_vectors.v[j][i]);

            double ue = Square_cylinder.is_insideU(0, 0, j, i + 1) ? 0.0 : 0.5 * (field_vectors.u[j][i + 1] + field_vectors.u[j][i]);
            double uw = Square_cylinder.is_insideU(0, 0, j, i - 1) ? 0.0 : 0.5 * (field_vectors.u[j][i - 1] + field_vectors.u[j][i]);
            double un = Square_cylinder.is_insideU(0, 0, j + 1, i) ? 0.0 : 0.5 * (field_vectors.u[j + 1][i] + field_vectors.u[j][i]);
            double us = Square_cylinder.is_insideU(0, 0, j - 1, i) ? 0.0 : 0.5 * (field_vectors.u[j - 1][i] + field_vectors.u[j][i]);

            double Ae = Domain_grid.dy(j);
            double Aw = Domain_grid.dy(j);
            double An = (Domain_grid.dx(i - 1) + Domain_grid.dx(i)) / 2;
            double As = An;

            double m_e = rho * ue * Ae;
            double m_w = rho * uw * Aw;
            double m_n = rho * vn * An;
            double m_s = rho * vs * As;

            double U_N = field_vectors.u[j + 1][i];
            double U_S = field_vectors.u[j - 1][i];
            double U_E = field_vectors.u[j][i + 1];
            double U_W = field_vectors.u[j][i - 1];
            double U_P = field_vectors.u[j][i];

            double d_pe = Domain_grid.dx(i);
            double d_pw = Domain_grid.dx(i - 1);
            double d_pn = (Domain_grid.dy(j) + Domain_grid.dy(j + 1)) / 2;
            double d_ps = (Domain_grid.dy(j) + Domain_grid.dy(j - 1)) / 2;

            double diff_e = mu * (U_E - U_P) * Ae / d_pe;
            double diff_w = mu * (U_P - U_W) * Aw / d_pw;
            double diff_n = mu * (U_N - U_P) * An / d_pn;
            double diff_s = mu * (U_P - U_S) * As / d_ps;

            // n-1 level — same wall clamping applied
            double vn_n_1 = (Square_cylinder.is_insideV(0, 0, j + 1, i - 1) || Square_cylinder.is_insideV(0, 0, j + 1, i)) ? 0.0
                          : 0.5 * (field_vectors.v_old[j + 1][i - 1] + field_vectors.v_old[j + 1][i]);

            double vs_n_1 = (Square_cylinder.is_insideV(0, 0, j, i - 1) || Square_cylinder.is_insideV(0, 0, j, i)) ? 0.0
                          : 0.5 * (field_vectors.v_old[j][i - 1] + field_vectors.v_old[j][i]);

            double ue_n_1 = Square_cylinder.is_insideU(0, 0, j, i + 1) ? 0.0 : 0.5 * (field_vectors.u_old[j][i + 1] + field_vectors.u_old[j][i]);
            double uw_n_1 = Square_cylinder.is_insideU(0, 0, j, i - 1) ? 0.0 : 0.5 * (field_vectors.u_old[j][i - 1] + field_vectors.u_old[j][i]);
            double un_n_1 = Square_cylinder.is_insideU(0, 0, j + 1, i) ? 0.0 : 0.5 * (field_vectors.u_old[j + 1][i] + field_vectors.u_old[j][i]);
            double us_n_1 = Square_cylinder.is_insideU(0, 0, j - 1, i) ? 0.0 : 0.5 * (field_vectors.u_old[j - 1][i] + field_vectors.u_old[j][i]);

            double m_e_n_1 = rho * ue_n_1 * Ae;
            double m_w_n_1 = rho * uw_n_1 * Aw;
            double m_n_n_1 = rho * vn_n_1 * An;
            double m_s_n_1 = rho * vs_n_1 * As;

            double U_N_n_1 = field_vectors.u_old[j + 1][i];
            double U_S_n_1 = field_vectors.u_old[j - 1][i];
            double U_E_n_1 = field_vectors.u_old[j][i + 1];
            double U_W_n_1 = field_vectors.u_old[j][i - 1];
            double U_P_n_1 = field_vectors.u_old[j][i];

            // diffusion terms at n-1
            double diff_e_n_1 = mu * (U_E_n_1 - U_P_n_1) * Ae / d_pe;
            double diff_w_n_1 = mu * (U_P_n_1 - U_W_n_1) * Aw / d_pw;
            double diff_n_n_1 = mu * (U_N_n_1 - U_P_n_1) * An / d_pn;
            double diff_s_n_1 = mu * (U_P_n_1 - U_S_n_1) * As / d_ps;

            double gamma = ((Domain_grid.dx(i - 1) + Domain_grid.dx(i)) / 2) * Domain_grid.dy(j);

            double Ru_x     = -(m_e * ue     - m_w * uw     + m_n * un     - m_s * us)     + (diff_e     - diff_w     + diff_n     - diff_s);
            double Ru_x_n_1 = -(m_e_n_1 * ue_n_1 - m_w_n_1 * uw_n_1 + m_n_n_1 * un_n_1 - m_s_n_1 * us_n_1) + (diff_e_n_1 - diff_w_n_1 + diff_n_n_1 - diff_s_n_1);

            field_vectors.uupp[j][i] = U_P + (dt / (rho * gamma)) * (ab1 * Ru_x + ab2 * Ru_x_n_1);
        }
    }

    /********** v predictor **********/
    for (int j = 1; j < Ny; ++j)
    {
        for (int i = 1; i < Nx - 1; ++i)
        {

            double xv = Domain_grid.getX(i);
            double yv = Domain_grid.getY(j);

            if (Square_cylinder.is_insideV(xv, yv, j, i))
            {
                field_vectors.vvpp[j][i] = 0;
                field_vectors.v[j][i]    = 0;
                continue;
            }

            // cross velocities: clamp to zero if either contributing u-face is a wall
            double ue = (Square_cylinder.is_insideU(0, 0, j, i + 1) || Square_cylinder.is_insideU(0, 0, j - 1, i + 1)) ? 0.0
                      : 0.5 * (field_vectors.u[j][i + 1] + field_vectors.u[j - 1][i + 1]);

            double uw = (Square_cylinder.is_insideU(0, 0, j, i) || Square_cylinder.is_insideU(0, 0, j - 1, i)) ? 0.0
                      : 0.5 * (field_vectors.u[j][i] + field_vectors.u[j - 1][i]);

            double vn = Square_cylinder.is_insideV(0, 0, j + 1, i) ? 0.0 : 0.5 * (field_vectors.v[j + 1][i] + field_vectors.v[j][i]);
            double vs = Square_cylinder.is_insideV(0, 0, j - 1, i) ? 0.0 : 0.5 * (field_vectors.v[j - 1][i] + field_vectors.v[j][i]);
            double ve = Square_cylinder.is_insideV(0, 0, j, i + 1) ? 0.0 : 0.5 * (field_vectors.v[j][i + 1] + field_vectors.v[j][i]);
            double vw = Square_cylinder.is_insideV(0, 0, j, i - 1) ? 0.0 : 0.5 * (field_vectors.v[j][i - 1] + field_vectors.v[j][i]);

            double Ae = (Domain_grid.dy(j) + Domain_grid.dy(j - 1)) / 2;
            double Aw = Ae;
            double An = Domain_grid.dx(i);
            double As = An;

            double m_e = rho * ue * Ae;
            double m_w = rho * uw * Aw;
            double m_n = rho * vn * An;
            double m_s = rho * vs * As;

            double V_N = field_vectors.v[j + 1][i];
            double V_S = field_vectors.v[j - 1][i];
            double V_E = field_vectors.v[j][i + 1];
            double V_W = field_vectors.v[j][i - 1];
            double V_P = field_vectors.v[j][i];

            double d_pe = (Domain_grid.dx(i) + Domain_grid.dx(i + 1)) / 2;
            double d_pw = (Domain_grid.dx(i) + Domain_grid.dx(i - 1)) / 2;
            double d_pn = Domain_grid.dy(j);
            double d_ps = Domain_grid.dy(j - 1);

            double diff_e = mu * (V_E - V_P) * Ae / d_pe;
            double diff_w = mu * (V_P - V_W) * Aw / d_pw;
            double diff_n = mu * (V_N - V_P) * An / d_pn;
            double diff_s = mu * (V_P - V_S) * As / d_ps;

            // n-1 level
            double ue_n_1 = (Square_cylinder.is_insideU(0, 0, j, i + 1) || Square_cylinder.is_insideU(0, 0, j - 1, i + 1)) ? 0.0
                          : 0.5 * (field_vectors.u_old[j][i + 1] + field_vectors.u_old[j - 1][i + 1]);

            double uw_n_1 = (Square_cylinder.is_insideU(0, 0, j, i) || Square_cylinder.is_insideU(0, 0, j - 1, i)) ? 0.0
                          : 0.5 * (field_vectors.u_old[j][i] + field_vectors.u_old[j - 1][i]);

            double vn_n_1 = Square_cylinder.is_insideV(0, 0, j + 1, i) ? 0.0 : 0.5 * (field_vectors.v_old[j + 1][i] + field_vectors.v_old[j][i]);
            double vs_n_1 = Square_cylinder.is_insideV(0, 0, j - 1, i) ? 0.0 : 0.5 * (field_vectors.v_old[j - 1][i] + field_vectors.v_old[j][i]);
            double ve_n_1 = Square_cylinder.is_insideV(0, 0, j, i + 1) ? 0.0 : 0.5 * (field_vectors.v_old[j][i + 1] + field_vectors.v_old[j][i]);
            double vw_n_1 = Square_cylinder.is_insideV(0, 0, j, i - 1) ? 0.0 : 0.5 * (field_vectors.v_old[j][i - 1] + field_vectors.v_old[j][i]);

            // fluxes at n-1
            double m_e_n_1 = rho * ue_n_1 * Ae;
            double m_w_n_1 = rho * uw_n_1 * Ae;
            double m_n_n_1 = rho * vn_n_1 * An;
            double m_s_n_1 = rho * vs_n_1 * As;

            double V_N_n_1 = field_vectors.v_old[j + 1][i];
            double V_S_n_1 = field_vectors.v_old[j - 1][i];
            double V_E_n_1 = field_vectors.v_old[j][i + 1];
            double V_W_n_1 = field_vectors.v_old[j][i - 1];
            double V_P_n_1 = field_vectors.v_old[j][i];

            // diffusion terms at n-1
            double diff_e_n_1 = mu * (V_E_n_1 - V_P_n_1) * Ae / d_pe;
            double diff_w_n_1 = mu * (V_P_n_1 - V_W_n_1) * Aw / d_pw;
            double diff_n_n_1 = mu * (V_N_n_1 - V_P_n_1) * An / d_pn;
            double diff_s_n_1 = mu * (V_P_n_1 - V_S_n_1) * As / d_ps;

            double gamma = Domain_grid.dx(i) * (Domain_grid.dy(j) + Domain_grid.dy(j - 1)) / 2;

            double Ru_y     = -(m_e * ve     - m_w * vw     + m_n * vn     - m_s * vs)     + (diff_e     - diff_w     + diff_n     - diff_s);
            double Ru_y_n_1 = -(m_e_n_1 * ve_n_1 - m_w_n_1 * vw_n_1 + m_n_n_1 * vn_n_1 - m_s_n_1 * vs_n_1) + (diff_e_n_1 - diff_w_n_1 + diff_n_n_1 - diff_s_n_1);

            field_vectors.vvpp[j][i] = V_P + (dt / (rho * gamma)) * (ab1 * Ru_y + ab2 * Ru_y_n_1);
        }
    }
}

  void Solver:: pressure_boundary(){}

/********************** Gauss-Seidel ***************************/
void Solver::Guessiedel(double dtt)
{

    int Nx = Domain_grid.getNx();
    int Ny = Domain_grid.getNy();

    double rho = fluid_property.getrho();
    double dt  = dtt;

    for (int iter = 0; iter < MaxIter; ++iter)
    {

        double maxerror = 0;

        // --- Cylinder wall Neumann BC (ghost-cell approach) ---
        // Set each solid cell neighbouring a wall-adjacent fluid cell equal to
        // that fluid cell's pressure so that dP/dn = 0 at the cylinder surface.
        // This must be done at the start of every iteration so GS always reads
        // the correct ghost value rather than the initial zero.
        for (int j = 1; j < Ny - 1; ++j)
        {
            for (int i = 1; i < Nx - 1; ++i)
            {
                bool left_face   = false;
                bool right_face  = false;
                bool bottom_face = false;
                bool top_face    = false;

                Square_cylinder.get_faces(0, 0, left_face, right_face, bottom_face, top_face, j, i);

                if (!(left_face || right_face || bottom_face || top_face))
                    continue;

                if (left_face)   field_vectors.P_next[j][i + 1] = field_vectors.P_next[j][i];
                if (right_face)  field_vectors.P_next[j][i - 1] = field_vectors.P_next[j][i];
                if (bottom_face) field_vectors.P_next[j + 1][i] = field_vectors.P_next[j][i];
                if (top_face)    field_vectors.P_next[j - 1][i] = field_vectors.P_next[j][i];
            }
        }

        // --- Gauss-Seidel sweep ---
        for (int j = 1; j < Ny - 1; ++j)
        {
            for (int i = 1; i < Nx - 1; ++i)
            {

                double x = Domain_grid.getX(i) + Domain_grid.dx(i) / 2;
                double y = Domain_grid.getY(j) + Domain_grid.dy(j) / 2;

                if (Square_cylinder.is_inside(x, y, j, i))
                    continue;

                double Ae = Domain_grid.dy(j);
                double Aw = Domain_grid.dy(j);
                double An = Domain_grid.dx(i);
                double As = Domain_grid.dx(i);

                double d_pe = (Domain_grid.dx(i) + Domain_grid.dx(i + 1)) / 2;
                double d_pw = (Domain_grid.dx(i) + Domain_grid.dx(i - 1)) / 2;
                double d_pn = (Domain_grid.dy(j) + Domain_grid.dy(j + 1)) / 2;
                double d_ps = (Domain_grid.dy(j) + Domain_grid.dy(j - 1)) / 2;

                double aE = Ae / d_pe;
                double aW = Aw / d_pw;
                double aN = An / d_pn;
                double aS = As / d_ps;

                double ap = aE + aW + aN + aS;

                double pN = field_vectors.P_next[j + 1][i];
                double pS = field_vectors.P_next[j - 1][i];
                double pE = field_vectors.P_next[j][i + 1];
                double pW = field_vectors.P_next[j][i - 1];

                double vpN = field_vectors.vvpp[j + 1][i];
                double vpS = field_vectors.vvpp[j][i];
                double upE = field_vectors.uupp[j][i + 1];
                double upW = field_vectors.uupp[j][i];

                double bp = -((rho * upE) * Ae - (rho * upW) * Aw + (rho * vpN) * An - (rho * vpS) * As) / dt;

                double PP = (aN * pN + aS * pS + aE * pE + aW * pW + bp) / ap;

                double newP = field_vectors.P[j][i] * (1 - omega) + omega * PP;

                maxerror = max(maxerror, fabs(newP - field_vectors.P_next[j][i]));

                field_vectors.P_next[j][i] = newP;
            }
        }

        // --- Domain boundary pressures ---
        for (int i = 0; i < Nx; ++i)
        {
            field_vectors.P_next[0][i]      = field_vectors.P_next[1][i];
            field_vectors.P_next[Ny - 1][i] = field_vectors.P_next[Ny - 2][i];
        }
        for (int j = 0; j < Ny; ++j)
        {
            field_vectors.P_next[j][0]      = field_vectors.P_next[j][1];
            field_vectors.P_next[j][Nx - 1] = 0;
        }

        field_vectors.P  = field_vectors.P_next;
        report_error = maxerror;

        if (maxerror < Max_error)
            break;
    }
}


void Solver::ConjugateGradient(double dtt)
{

    int Nx = Domain_grid.getNx();
    int Ny = Domain_grid.getNy();

    double rho = fluid_property.getrho();
    double dt  = dtt;

    // -----------------------------------------------------------------------
    // Build a list of active (fluid) cell indices once per call.
    // Cells are stored as (j,i) pairs; this avoids re-testing is_inside
    // inside every CG iteration.
    // -----------------------------------------------------------------------
    std::vector<std::pair<int,int>> fluid_cells;
    fluid_cells.reserve(Nx * Ny);

    for (int j = 1; j < Ny - 1; ++j)
    {
        for (int i = 1; i < Nx - 1; ++i)
        {
            double x = Domain_grid.getX(i) + Domain_grid.dx(i) / 2;
            double y = Domain_grid.getY(j) + Domain_grid.dy(j) / 2;

            if (!Square_cylinder.is_inside(x, y, j, i))
                fluid_cells.push_back({j, i});
        }
    }

    int Nf = (int)fluid_cells.size();

    // -----------------------------------------------------------------------
    // Helper: apply ghost-cell Neumann BC at cylinder walls and domain edges.
    // Called once before the CG loop and after every pressure update so that
    // stencil reads across boundaries always see the correct values.
    // -----------------------------------------------------------------------
    auto apply_boundary = [&](std::vector<std::vector<double>> &P)
    {
        // Cylinder ghost cells: solid cell = adjacent fluid cell (dP/dn = 0)
        for (int j = 1; j < Ny - 1; ++j)
        {
            for (int i = 1; i < Nx - 1; ++i)
            {
                bool left_face   = false;
                bool right_face  = false;
                bool bottom_face = false;
                bool top_face    = false;

                Square_cylinder.get_faces(0, 0, left_face, right_face, bottom_face, top_face, j, i);

                if (!(left_face || right_face || bottom_face || top_face))
                    continue;

                if (left_face)   P[j][i + 1] = P[j][i];
                if (right_face)  P[j][i - 1] = P[j][i];
                if (bottom_face) P[j + 1][i] = P[j][i];
                if (top_face)    P[j - 1][i] = P[j][i];
            }
        }

        // Domain pressure boundaries
        for (int i = 0; i < Nx; ++i)
        {
            P[0][i]      = P[1][i];
            P[Ny - 1][i] = P[Ny - 2][i];
        }
        for (int j = 0; j < Ny; ++j)
        {
            P[j][0]      = P[j][1];
            P[j][Nx - 1] = 0;
        }
    };

    // -----------------------------------------------------------------------
    // Helper: matrix-free stencil  Ap = A * p_field
    // Writes result into Ap_field for every fluid cell.
    // -----------------------------------------------------------------------
    auto stencil = [&](const std::vector<std::vector<double>> &p_field,
                             std::vector<std::vector<double>> &Ap_field)
    {
        for (auto &[j, i] : fluid_cells)
        {
            double Ae = Domain_grid.dy(j);
            double Aw = Domain_grid.dy(j);
            double An = Domain_grid.dx(i);
            double As = Domain_grid.dx(i);

            double d_pe = (Domain_grid.dx(i) + Domain_grid.dx(i + 1)) / 2;
            double d_pw = (Domain_grid.dx(i) + Domain_grid.dx(i - 1)) / 2;
            double d_pn = (Domain_grid.dy(j) + Domain_grid.dy(j + 1)) / 2;
            double d_ps = (Domain_grid.dy(j) + Domain_grid.dy(j - 1)) / 2;

            double aE = Ae / d_pe;
            double aW = Aw / d_pw;
            double aN = An / d_pn;
            double aS = As / d_ps;
            double ap = aE + aW + aN + aS;

            Ap_field[j][i] = ap * p_field[j][i]
                           - aE * p_field[j][i + 1]
                           - aW * p_field[j][i - 1]
                           - aN * p_field[j + 1][i]
                           - aS * p_field[j - 1][i];
        }
    };

    // -----------------------------------------------------------------------
    // Helper: dot product over fluid cells only
    // -----------------------------------------------------------------------
    auto dot = [&](const std::vector<std::vector<double>> &A,
                   const std::vector<std::vector<double>> &B) -> double
    {
        double sum = 0.0;
        for (auto &[j, i] : fluid_cells)
            sum += A[j][i] * B[j][i];
        return sum;
    };

    // -----------------------------------------------------------------------
    // Build RHS vector b (same formula as Guessiedel)
    // -----------------------------------------------------------------------
    std::vector<std::vector<double>> b(Ny, std::vector<double>(Nx, 0.0));

    for (auto &[j, i] : fluid_cells)
    {
        double Ae = Domain_grid.dy(j);
        double An = Domain_grid.dx(i);

        double upE = field_vectors.uupp[j][i + 1];
        double upW = field_vectors.uupp[j][i];
        double vpN = field_vectors.vvpp[j + 1][i];
        double vpS = field_vectors.vvpp[j][i];

        b[j][i] = -((rho * upE) * Ae - (rho * upW) * Ae + (rho * vpN) * An - (rho * vpS) * An) / dt;
    }

    // -----------------------------------------------------------------------
    // Initialise p from current P_next, apply boundary conditions
    // -----------------------------------------------------------------------
    std::vector<std::vector<double>> p     = field_vectors.P_next;
    std::vector<std::vector<double>> Ap    (Ny, std::vector<double>(Nx, 0.0));
    std::vector<std::vector<double>> r     (Ny, std::vector<double>(Nx, 0.0));
    std::vector<std::vector<double>> d     (Ny, std::vector<double>(Nx, 0.0));
    std::vector<std::vector<double>> Ad    (Ny, std::vector<double>(Nx, 0.0));

    apply_boundary(p);

    // r = b - A*p0
    stencil(p, Ap);
    for (auto &[j, i] : fluid_cells)
        r[j][i] = b[j][i] - Ap[j][i];

    // d = r
    for (auto &[j, i] : fluid_cells)
        d[j][i] = r[j][i];

    double r_dot_r = dot(r, r);

    // -----------------------------------------------------------------------
    // CG iterations
    // -----------------------------------------------------------------------
    for (int iter = 0; iter < MaxIter; ++iter)
    {
        // Apply ghost/domain BCs to search direction d
        apply_boundary(d);

        // Ad = A * d
        stencil(d, Ad);

        double d_dot_Ad = dot(d, Ad);

        if (fabs(d_dot_Ad) < 1e-30)
            break;

        double alpha = r_dot_r / d_dot_Ad;

        // p = p + alpha * d
        // r_new = r - alpha * Ad
        double maxerror = 0.0;
        for (auto &[j, i] : fluid_cells)
        {
            double p_old = p[j][i];
            p[j][i] += alpha * d[j][i];
            r[j][i] -= alpha * Ad[j][i];
            maxerror = max(maxerror, fabs(p[j][i] - p_old));
        }

        apply_boundary(p);

        report_error = maxerror;

        if (maxerror < Max_error)
            break;

        double r_dot_r_new = dot(r, r);

        if (fabs(r_dot_r) < 1e-30)
            break;

        double beta = r_dot_r_new / r_dot_r;
        r_dot_r = r_dot_r_new;

        // d = r + beta * d
        for (auto &[j, i] : fluid_cells)
            d[j][i] = r[j][i] + beta * d[j][i];
    }

    // -----------------------------------------------------------------------
    // Write result back to P_next and P
    // -----------------------------------------------------------------------
    field_vectors.P_next = p;
    field_vectors.P      = p;
}

/********************* Velocity Correction *************************/
void Solver::correction_velocity(double dtt)
{

    int Nx = Domain_grid.getNx();
    int Ny = Domain_grid.getNy();

    double rho = fluid_property.getrho();
    double dt  = dtt;

    for (int j = 1; j < Ny - 1; ++j)
    {
        for (int i = 1; i < Nx; ++i)
        {
            double xu = Domain_grid.getX(i);
            double yu = Domain_grid.getY(j);

            if (Square_cylinder.is_insideU(xu, yu, j, i))
            {
                field_vectors.u_next[j][i] = 0;
                continue;
            }

            field_vectors.u_next[j][i] = field_vectors.uupp[j][i] - dt * (field_vectors.P_next[j][i] - field_vectors.P_next[j][i - 1]) / (rho * (Domain_grid.dx(i) + Domain_grid.dx(i - 1)) / 2);
        }
    }

    for (int j = 1; j < Ny; ++j)
    {
        for (int i = 1; i < Nx - 1; ++i)
        {
            double xv = Domain_grid.getX(i);
            double yv = Domain_grid.getY(j);

            if (Square_cylinder.is_insideV(xv, yv, j, i))
            {
                field_vectors.v_next[j][i] = 0;
                continue;
            }

            field_vectors.v_next[j][i] = field_vectors.vvpp[j][i] - dt * (field_vectors.P_next[j][i] - field_vectors.P_next[j - 1][i]) / (rho * (Domain_grid.dy(j) + Domain_grid.dy(j - 1)) / 2);
        }
    }
}

/********************* MAIN SOLVER LOOP ***************************/
void Solver::solve(double ultimate_time)
{

    double sampling_Cdp     = 0;
    double Time_averaged_Cdp = 0;
    double sampling_Cdf     = 0;
    double Time_averaged_Cdf = 0;
    double sampling_Cl      = 0;
    double Time_averaged_Cl  = 0;
    double Tavg = 0;

    int Nx = Domain_grid.getNx();
    int Ny = Domain_grid.getNy();

    double rho = fluid_property.getrho();
    double mu  = fluid_property.getviscosity();
    double Un  = fluid_property.getinlet_average();
    double dt  = initialdt;

    bool key=true;

    if (ReynoldsNumber<50)
    key=false;

    if(key)
    {

    // Asymmetric perturbation to trigger vortex shedding
    for (int j = 1; j < Ny; ++j)
    {
        for (int i = 1; i < Nx - 1; ++i)
        {
            if (Square_cylinder.is_insideV(0, 0, j, i))
                continue;

            double yv = Domain_grid.getY(j);

            if (yv >= 9.5 && yv <= 10.5)
                field_vectors.v[j][i] += 0.01 * Un * sin(M_PI * (yv - 9.5));
        }
    }
}
    while (flowtime < ultimate_time)
    {

        field_vectors.u_old = field_vectors.u;
        field_vectors.v_old = field_vectors.v;

        Boundary_condition(dt);

        field_vectors.uupp = field_vectors.u;
        field_vectors.vvpp = field_vectors.v;

        Interrior_Velocity(dt);
        pressure_boundary();

 if (pressure_solver == 1)
    ConjugateGradient(dt);
else
    Guessiedel(dt);

        
        correction_velocity(dt);

        // Re-apply outlet u convective BC after correction
        for (int j = 0; j < Ny; ++j)
        {
            field_vectors.u_next[j][Nx] = field_vectors.u[j][Nx] - (field_vectors.u[j][Nx] - field_vectors.u[j][Nx - 1]) * (Un * dt / Domain_grid.dx(Nx - 1));
        }

        field_vectors.u = field_vectors.u_next;
        field_vectors.v = field_vectors.v_next;

        ++step_count;

        // time averaging
        if (flowtime >= 50.0)
        {
            for (int j = 0; j < Ny; ++j)
            {
                for (int i = 0; i <= Nx; ++i)
                    field_vectors.sumu[j][i] += field_vectors.u[j][i] * dt;
            }

            double CD  = Drag_pressure();
            double CDF = Drag_friction();
            double CL  = Lift_coefficient();

            sampling_Cdp += CD  * dt;
            sampling_Cdf += CDF * dt;
            sampling_Cl  += CL  * dt;
            Tavg         += dt;
            Tavg_stored   = Tavg;

            Time_averaged_Cdp = sampling_Cdp / Tavg;
            Time_averaged_Cdf = sampling_Cdf / Tavg;
            Time_averaged_Cl  = sampling_Cl  / Tavg;

            CL_history.push_back(CL);
            Time_history.push_back(flowtime);
            Time_period += dt;

           cout << " Averaged Cdp = " << Time_averaged_Cdp << "\t" << " Averaged Cdf = " << Time_averaged_Cdf << "\t" << " Averaged total Cd= "<<Time_averaged_Cdp+ Time_averaged_Cdf<<"\t"<<" Averaged Cl = " << Time_averaged_Cl << endl;
        }
        else
        {

          cout<<  Drag_friction()<<endl;
 
          cout << " Instant Cdp = " << Drag_pressure() << '\t' << "Instant Cdf = " << Drag_friction() << '\t' << "  Instant Total Cd= "<< Drag_pressure() + Drag_friction()<<'\t'<< "instant Cl = " << Lift_coefficient() << '\t' << endl;
        }

        // CFL condition to update time step
        double min_stable_dt = initialdt;
        double Max_velocity  = 0.0;

        for (int j = 1; j < Ny; ++j)
        {
            for (int i = 1; i < Nx - 1; ++i)
            {
                double uvel = 0.5 * (field_vectors.u[j][i] + field_vectors.u[j][i + 1]);
                double vvel = 0.5 * (field_vectors.v[j][i] + field_vectors.v[j + 1][i]);

                double V_local = sqrt(uvel * uvel + vvel * vvel);

                Max_velocity = max(Max_velocity, V_local);

                if (V_local > 1e-4)
                {
                    double local_dt_conv = CFD_conv * min(Domain_grid.dx(i), Domain_grid.dy(j)) / V_local;
                    double local_dt_dif  = CFL_diff  * min(Domain_grid.dx(i), Domain_grid.dy(j)) / (mu / rho);

                    double min_internal_dt = min(local_dt_conv, local_dt_dif);
                    min_stable_dt = min(min_stable_dt, min_internal_dt);
                }
            }
        }

        if (Max_velocity > 1e-4)
            dt = min_stable_dt;
        else
            dt = initialdt;

        // post processing
        Monior(flowtime, dt);

        if (flowtime > 160.0)
            export_paraview(flowtime);

        // time update
        flowtime += dt;
    }
}

/********************* Drag — Pressure *************************/
double Solver::Drag_pressure()
{

    int Nx = Domain_grid.getNx();
    int Ny = Domain_grid.getNy();

    double rho = fluid_property.getrho();
    double Uin = fluid_property.getinlet_average();
    double D   = Domain_grid.getD();

    double Fx = 0.0;

    for (int j = 1; j < Ny - 1; ++j)
    {
        for (int i = 1; i < Nx - 1; ++i)
        {
            bool left_face   = false;
            bool right_face  = false;
            bool bottom_face = false;
            bool top_face    = false;

            Square_cylinder.get_faces(Domain_grid.getX(i), Domain_grid.getY(j), left_face, right_face, bottom_face, top_face, j, i);

            if (!(left_face || right_face || top_face || bottom_face))
                continue;

            double dS = 0.0;
            double nx = 0.0;

            if (left_face)  { nx = -1.0;  dS = Domain_grid.dy(j); }
            if (right_face) { nx =  1.0;  dS = Domain_grid.dy(j); }

            if (left_face || right_face)
                Fx += (-field_vectors.P[j][i] * nx) * dS;
        }
    }

    return Cdp = (2.0 * Fx) / (rho * Uin * Uin * D);
}

/********************* Drag — Friction *************************/

double Solver::Drag_friction()
{

    int Nx = Domain_grid.getNx();
    int Ny = Domain_grid.getNy();

    double rho = fluid_property.getrho();
    double mu  = fluid_property.getviscosity();
    double Uin = fluid_property.getinlet_average();
    double D   = Domain_grid.getD();

    double Fx = 0.0;

    for (int j = 1; j < Ny - 1; ++j)
    {
        for (int i = 1; i < Nx - 1; ++i)
        {
            bool left_face   = false;
            bool right_face  = false;
            bool bottom_face = false;
            bool top_face    = false;

            Square_cylinder.get_faces(Domain_grid.getX(i), Domain_grid.getY(j), left_face, right_face, bottom_face, top_face, j, i);

            if (!(left_face || right_face || bottom_face || top_face))
                continue;

            // ---------------- BOTTOM FACE ----------------
            if (bottom_face)
            {
            double dS     = Domain_grid.dx(i);

            //du/dy

            double dy_half = Domain_grid.dy(j) / 2;
            double u_centre = 0.5 * (field_vectors.u[j][i] + field_vectors.u[j][i + 1]);
            double du_dy = (-0.5*u_centre / dy_half);

            //dv/dx
            double dx_mean= (Domain_grid.dx(i)+ Domain_grid.dx(i+1))/2;
            double dv_dx= (field_vectors.v[j][i+1]-field_vectors.v[j][i])/dx_mean;
            //tau_xy
            double tau_xy = mu*(du_dy);
         

            Fx += -tau_xy * dS;

            
                


            }

            // ---------------- TOP FACE ----------------
            if (top_face)
            {
                double dS      = Domain_grid.dx(i);
                //du/dy
                double dy_half = Domain_grid.dy(j) / 2;
                double u_centre = (field_vectors.u[j][i] + field_vectors.u[j][i + 1]);
                double du_dy =  (0.5*u_centre / dy_half);
                //dv/dx
                 double dx_mean= (Domain_grid.dx(i)+ Domain_grid.dx(i+1))/2;
                 double dv_dx= (field_vectors.v[j+1][i+1]-field_vectors.v[j+1][i])/dx_mean;
                //tau_xy
                double tau_xy = mu*(du_dy);

               
                Fx += (tau_xy) * dS;

            }

            bool Permission=false;
           if (Permission){
            // ---------------- LEFT FACE ----------------
            if(left_face)
            {
                 
          double dS   = Domain_grid.dy(j);
         //du/dx    
         double du_dx=-field_vectors.u[j][i]/Domain_grid.dx(i);
                 double tau_xx=mu*(2*du_dx);
                Fx += -1*(tau_xx) * dS;
                 
            }
// ---------------- RIGHT FACE ----------------
            if(right_face)
            {

            double dS      = Domain_grid.dy(j);

            //dv/dx

             double du_dx=field_vectors.u[j][i+1]/Domain_grid.dx(i);
            double tau_xx=mu*(2*du_dx);
                Fx += (tau_xx) * dS;
               
               

            }
        }




        }
    }

    return Cdf = (2.0 * Fx) / (rho * Uin * Uin * D);
}





/********************* Lift Coefficient *************************/
double Solver::Lift_coefficient()
{

    int Nx = Domain_grid.getNx();
    int Ny = Domain_grid.getNy();

    double rho = fluid_property.getrho();
    double Uin = fluid_property.getinlet_average();
    double D   = Domain_grid.getD();
        double mu  = fluid_property.getviscosity();

    double Fy = 0.0;

    for (int j = 1; j < Ny - 1; ++j)
    {
        for (int i = 1; i < Nx - 1; ++i)
        {
            bool left_face   = false;
            bool right_face  = false;
            bool bottom_face = false;
            bool top_face    = false;

            Square_cylinder.get_faces(Domain_grid.getX(i), Domain_grid.getY(j), left_face, right_face, bottom_face, top_face, j, i);

            if (!(left_face || right_face || bottom_face || top_face))
                continue;

            double dS = Domain_grid.dx(i);

            // ---------------- BOTTOM FACE ----------------
            if (bottom_face)
            {
                double ny = -1.0;
                Fy += (-field_vectors.P[j][i] * ny) * dS;

          //=======================================//



            //dv/dy
            double dy= Domain_grid.dy(j);
            double dv_dy= field_vectors.v[j][i]/dy;
            //tau_yy
            double tau_yy = mu*(2*dv_dy);

            Fy += (tau_yy * ny) * dS;

            }

            // ---------------- TOP FACE ----------------
            if (top_face)
            {
                double ny = 1.0;
                Fy += (-field_vectors.P[j][i] * ny) * dS;

            //======================================//

            //dv/dy
            double dy= Domain_grid.dy(j);
            double dv_dy= field_vectors.v[j+1][i]/dy;
            //tau_yy
            double tau_yy = mu*(2*dv_dy);
         
            }
        }
    }

    return Cl = (2.0 * Fy) / (rho * Uin * Uin * D);
}

/********************* Generate Report *************************/
void Solver::generate_report()
{

    int Nx = Domain_grid.getNx();
    int Ny = Domain_grid.getNy();

    std::ofstream ContourV("Contour_V.txt");
    std::ofstream Contouru("Contour_u.txt");
    std::ofstream Contourv("Contour_v.txt");
    std::ofstream ContourP("Contour_P.txt");
    std::ofstream Recirculation("Recirculation2.txt");
    std::ofstream Recirculation_mean("Recirculation_mean.txt");

    if (!Contouru.is_open())
    {
        std::cerr << "Error opening contour file!\n";
        return;
    }

    for (int j = 0; j < Ny; ++j)
    {
        double y_node_start = Domain_grid.getY(j);
        double dy = Domain_grid.dy(j);

        for (int i = 0; i < Nx; ++i)
        {
            double x_node_start = Domain_grid.getX(i);
            double dx = Domain_grid.dx(i);

            double x_plot = x_node_start + 0.5 * dx;
            double y_plot = y_node_start + 0.5 * dy;

            double P_val = field_vectors.P[j][i];

            double u_avg = 0.5 * (field_vectors.u[j][i] + field_vectors.u[j][i + 1]);
            double v_avg = 0.5 * (field_vectors.v[j][i] + field_vectors.v[j + 1][i]);
            double V_avg = std::sqrt(u_avg * u_avg + v_avg * v_avg);

            ContourV << x_plot << "\t" << y_plot << "\t" << V_avg << "\n";
            Contouru << x_plot << "\t" << y_plot << "\t" << u_avg << "\n";
            Contourv << x_plot << "\t" << y_plot << "\t" << v_avg << "\n";
            ContourP << x_plot << "\t" << y_plot << "\t" << P_val << "\n";
        }

        double x_wall = Domain_grid.getX(Nx);
        double y_plot = y_node_start + 0.5 * dy;

        double P_wall = field_vectors.P[j][Nx - 1];
        double v_avg  = 0.5 * (field_vectors.v[j][Nx - 1] + field_vectors.v[j + 1][Nx - 1]);
        double u_wall = field_vectors.u[j][Nx];
        double V_wall = std::sqrt(u_wall * u_wall + v_avg * v_avg);

        ContourV << x_wall << "\t" << y_plot << "\t" << V_wall << "\n";
        Contouru << x_wall << "\t" << y_plot << "\t" << u_wall << "\n";
        Contourv << x_wall << "\t" << y_plot << "\t" << v_avg  << "\n";
        ContourP << x_wall << "\t" << y_plot << "\t" << P_wall << "\n";

        ContourV << "\n";  Contouru << "\n";  Contourv << "\n";  ContourP << "\n";
    }

    int jj_recirc = -1;
    double min_diff = 1e9;

    for (int j = 0; j < Ny; ++j)
    {
        double y_center = Domain_grid.getY(j) + 0.5 * Domain_grid.dy(j);
        double diff = std::abs(y_center - 10.0);

        if (diff < min_diff)
        {
            min_diff = diff;
            jj_recirc = j;
        }
    }

    // FIX: divide by Tavg_stored (time since t=30), not total flowtime
    double tavg = (Tavg_stored > 0.0) ? Tavg_stored : flowtime;

    for (int i = 0; i <= Nx; ++i)
    {
        double uu  = field_vectors.u[jj_recirc][i];
        double uuu = field_vectors.sumu[jj_recirc][i] / tavg;
        double x   = Domain_grid.getX(i);
        Recirculation      << x << " " << uu  << "\n";
        Recirculation_mean << x << " " << uuu << "\n";
    }

    ContourV.close();
    Contouru.close();
    Contourv.close();
    ContourP.close();
    Recirculation.close();
    Recirculation_mean.close();
    std::cout << "Contour data saved\n";
}

/********************* Monitor *************************/
void Solver::Monior(double flowtime, double dt)
{

    int Nx = Domain_grid.getNx();
    int Ny = Domain_grid.getNy();

    double timestep = dt;

   cout << "time = " << setw(6) << flowtime << '\t' << "   dt= " << timestep << '\t' << "   u = " << field_vectors.u[Ny / 10][Nx / 10] << '\t' << "Error=  " << report_error << endl;

    ofstream forceFile("Forces.txt", ios::app);
    forceFile << setw(12) << flowtime << setw(15) << Cdp << setw(15) << Cdf << setw(15) << Cl << endl;
    forceFile.close();
}

/********************* ParaView Export *************************/
void Solver::export_paraview(double flowtime)
{

    static int last_written_second = -1;
    int current_second = static_cast<int>(flowtime);

    // export once per second
    if (current_second <= last_written_second)
        return;

    last_written_second = current_second;

    int Nx = Domain_grid.getNx();
    int Ny = Domain_grid.getNy();

    std::ostringstream fname;
    fname << "flow_" << current_second << ".vts";
    std::string filename = fname.str();
    std::ofstream vtk(filename);

    if (!vtk.is_open())
    {
        std::cerr << "Error opening ParaView file\n";
        return;
    }

    vtk << "<?xml version=\"1.0\"?>\n";
    vtk << "<VTKFile type=\"StructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\">\n";
    vtk << "<StructuredGrid WholeExtent=\"0 " << Nx << " 0 " << Ny << " 0 0\">\n";
    vtk << "<Piece Extent=\"0 " << Nx << " 0 " << Ny << " 0 0\">\n";

    vtk << "<Points>\n";
    vtk << "<DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">\n";
    for (int j = 0; j <= Ny; ++j)
        for (int i = 0; i <= Nx; ++i)
            vtk << Domain_grid.getX(i) << " " << Domain_grid.getY(j) << " 0.0\n";
    vtk << "</DataArray>\n</Points>\n";

    vtk << "<CellData Scalars=\"Pressure\">\n";

    vtk << "<DataArray type=\"Float64\" Name=\"Pressure\" format=\"ascii\">\n";
    for (int j = 0; j < Ny; ++j)
        for (int i = 0; i < Nx; ++i)
            vtk << field_vectors.P[j][i] << "\n";
    vtk << "</DataArray>\n";

    vtk << "<DataArray type=\"Float64\" Name=\"VelocityMagnitude\" format=\"ascii\">\n";
    for (int j = 0; j < Ny; ++j)
    {
        for (int i = 0; i < Nx; ++i)
        {
            double u_avg = 0.5 * (field_vectors.u[j][i] + field_vectors.u[j][i + 1]);
            double v_avg = 0.5 * (field_vectors.v[j][i] + field_vectors.v[j + 1][i]);
            vtk << std::sqrt(u_avg * u_avg + v_avg * v_avg) << "\n";
        }
    }
    vtk << "</DataArray>\n";

    vtk << "</CellData>\n";
    vtk << "</Piece>\n</StructuredGrid>\n</VTKFile>\n";

    vtk.close();
    std::cout << "ParaView export written: " << filename << std::endl;
}

/********************* Strouhal Number *************************/
double Solver::compute_strouhal()
{
     std::ofstream CLfile ("CL_history.txt");
    for (size_t i = 0; i < CL_history.size(); ++i) {
        CLfile << Time_history[i] << " " << CL_history[i] << std::endl;

    }   
        CLfile.close();


    int Nsig = (int)CL_history.size();
    if (Nsig < 4 || (int)Time_history.size() < 4)
        return 0.0;

    double t0      = Time_history.front();
    double t1      = Time_history.back();
    double Twindow = t1 - t0;

    if (Twindow <= 0.0)
        return 0.0;

    // Resample CL onto a uniform grid before FFT
    // (raw CL_history has non-uniform spacing due to adaptive dt)
    int Nuni = 1;
    while (Nuni < Nsig) Nuni <<= 1;

    double dt_uni = Twindow / (Nuni - 1);

    std::vector<double> cl_uniform(Nuni);
    int src = 0;
    for (int k = 0; k < Nuni; ++k)
    {
        double t = t0 + k * dt_uni;
        while (src < Nsig - 2 && Time_history[src + 1] < t) ++src;

        double t_lo = Time_history[src];
        double t_hi = (src + 1 < Nsig) ? Time_history[src + 1] : t_lo;
        double frac = (t_hi > t_lo) ? (t - t_lo) / (t_hi - t_lo) : 0.0;

        cl_uniform[k] = CL_history[src] + frac * (CL_history[min(src + 1, Nsig - 1)] - CL_history[src]);
    }

    // Remove mean
    double mean = std::accumulate(cl_uniform.begin(), cl_uniform.end(), 0.0) / Nuni;
    for (auto &v : cl_uniform) v -= mean;

    // FFT
    std::vector<double> magnitude;
    FFT(cl_uniform, magnitude);

    // Find dominant frequency (skip DC bin 0)
    int peak_index = 1;
    for (int i = 2; i < (int)magnitude.size(); ++i)
    {
        if (magnitude[i] > magnitude[peak_index])
            peak_index = i;
    }

    double fs   = 1.0 / dt_uni;
    double freq = (double)peak_index * fs / Nuni;
    double D    = Domain_grid.getD();
    double U    = fluid_property.getinlet_average();
    double St   = freq * D / U;

    // Sanity check: fall back to zero-crossing if FFT gives implausible result
    if (St < 0.05 || St > 0.5)
    {
        const double T_min_gap = 3.0;
        std::vector<double> cross_times;
        double t_prev = -1e9;

        for (int k = 1; k < Nsig; ++k)
        {
            if (CL_history[k - 1] < 0.0 && CL_history[k] >= 0.0)
            {
                double tc = Time_history[k];
                if (tc - t_prev >= T_min_gap)
                {
                    cross_times.push_back(tc);
                    t_prev = tc;
                }
            }
        }

        int Nc = (int)cross_times.size();
        if (Nc < 2)
            return 0.0;

        int use = min(4, Nc - 1);
        double Tperiod = (cross_times[Nc - 1] - cross_times[Nc - 1 - use]) / use;
        St = D / (U * Tperiod);
    }

    return St;
}

/********************* RMS *************************/
double Solver::RMS(const std::vector<double> &signal)
{
    double sum_squares = 0.0;
    double Mean = std::accumulate(signal.begin(), signal.end(), 0.0) / signal.size();
    for (const auto &val : signal)
        sum_squares += (val - Mean) * (val - Mean);
    return sqrt(sum_squares / signal.size());
}

/********************* FFT *************************/
void Solver::FFT(const std::vector<double> &signal, std::vector<double> &magnitude)
{

    int N    = signal.size();
    int Nfft = 1;
    while (Nfft < N) Nfft <<= 1;

    std::vector<std::complex<double>> data(Nfft);

    for (int i = 0; i < N;    ++i) data[i] = signal[i];
    for (int i = N; i < Nfft; ++i) data[i] = 0.0;

    std::function<void(std::vector<std::complex<double>> &)> fft = [&](std::vector<std::complex<double>> &x)
    {
        int n = x.size();
        if (n <= 1) return;

        std::vector<std::complex<double>> even(n / 2), odd(n / 2);
        for (int i = 0; i < n / 2; ++i)
        {
            even[i] = x[2 * i];
            odd[i]  = x[2 * i + 1];
        }

        fft(even);
        fft(odd);

        for (int k = 0; k < n / 2; ++k)
        {
            std::complex<double> t = std::polar(1.0, -2 * M_PI * k / n) * odd[k];
            x[k]         = even[k] + t;
            x[k + n / 2] = even[k] - t;
        }
    };

    fft(data);

    magnitude.resize(Nfft / 2);
    for (int i = 0; i < Nfft / 2; ++i)
        magnitude[i] = std::abs(data[i]);
}

/********************* pressure_face (unused) *************************/
double Solver::pressure_face(int i, int j)
{
    return field_vectors.P[j][i];
}
