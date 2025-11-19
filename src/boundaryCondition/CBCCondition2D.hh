/* This file is part of the Palabos library.
 *
 * The Palabos softare is developed since 2011 by FlowKit-Numeca Group Sarl
 * (Switzerland) and the University of Geneva (Switzerland), which jointly
 * own the IP rights for most of the code base. Since October 2019, the
 * Palabos project is maintained by the University of Geneva and accepts
 * source code contributions from the community.
 *
 * Contact:
 * Jonas Latt
 * Computer Science Department
 * University of Geneva
 * 7 Route de Drize
 * 1227 Carouge, Switzerland
 * jonas.latt@unige.ch
 *
 * The most recent release of Palabos can be downloaded at
 * <https://palabos.unige.ch/>
 *
 * The library Palabos is free software: you can redistribute it and/or
 * modify it under the terms of the GNU Affero General Public License as
 * published by the Free Software Foundation, either version 3 of the
 * License, or (at your option) any later version.
 *
 * The library is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU Affero General Public License for more details.
 *
 * You should have received a copy of the GNU Affero General Public License
 * along with this program.  If not, see <http://www.gnu.org/licenses/>.
 */

/** \file
 * Neumann boundary conditions -- generic implementation.
 */
#ifndef CBC_CONDITION_2D_HH
#define CBC_CONDITION_2D_HH

#include "boundaryCondition/CBCCondition2D.h"
#include "core/dynamicsIdentifiers.h"
#include "latticeBoltzmann/indexTemplates.h"

namespace plb {

template <
    typename T, template <typename U> class Descriptor, unsigned int direction, int orientation>
void CBCFunctional2D<T, Descriptor, direction, orientation>::process(
    Box2D domain, BlockLattice2D<T, Descriptor> &lattice)
{
    T cs2 = Descriptor<T>::cs2;
    T cs = std::sqrt(Descriptor<T>::cs2);
    T gamma = 0.75;
    if (direction == 0) {
        for (plint iX = domain.x0; iX <= domain.x1; ++iX) {
            for (plint iY = domain.y0; iY <= domain.y1; ++iY) {
                T Lx1, Lx2, Lx3;
                T rho00, rho10, rho20, drhodx, rho01, rho0m1, drhody, drhodt;
                Array<T, 2> u00, u10, u20, dudx, u01, u0m1, dudy, dudt;

                rho00 = lattice.get(iX, iY).computeDensity();
                rho10 = lattice.get(iX - orientation, iY).computeDensity();
                rho20 = lattice.get(iX - 2 * orientation, iY).computeDensity();

                lattice.get(iX, iY).computeVelocity(u00);
                lattice.get(iX - orientation, iY).computeVelocity(u10);
                lattice.get(iX - 2 * orientation, iY).computeVelocity(u20);

                rho0m1 = lattice.get(iX, iY - 1).computeDensity();
                rho01 = lattice.get(iX, iY + 1).computeDensity();

                lattice.get(iX, iY - 1).computeVelocity(u0m1);
                lattice.get(iX, iY + 1).computeVelocity(u01);

                drhodx = -orientation * fd::fwd_diff(rho00, rho10, rho20);
                dudx[0] = -orientation * fd::fwd_diff(u00[0], u10[0], u20[0]);
                dudx[1] = -orientation * fd::fwd_diff(u00[1], u10[1], u20[1]);

                drhody = fd::ctl_diff(rho01, rho0m1);
                dudy[0] = fd::ctl_diff(u01[0], u0m1[0]);
                dudy[1] = fd::ctl_diff(u01[1], u0m1[1]);

                Lx1 =
                    (orientation == -1) ? (u00[0] - cs) * (cs2 * drhodx - rho00 * cs * dudx[0]) : 0;
                Lx2 = (u00[0] * orientation > 0) ? u00[0] * dudx[1] : 0;
                Lx3 =
                    (orientation == 1) ? (u00[0] + cs) * (cs2 * drhodx + rho00 * cs * dudx[0]) : 0;

                drhodt = -1 / (2 * cs2) * (Lx1 + Lx3);
                dudt[0] = 1 / (2 * cs * rho00) * (Lx1 - Lx3);
                dudt[1] = -Lx2;

                drhodt -= gamma * (u00[1] * drhody + rho00 * dudy[1]);
                dudt[0] -= gamma * u00[1] * dudy[0];
                dudt[1] -= gamma * (cs2 / rho00 * drhody + u00[1] * dudy[1]);

                lattice.get(iX, iY).defineDensity(rho00 + drhodt);
                lattice.get(iX, iY).defineVelocity(u00 + dudt);
            }
        }

    } else if (direction == 1) {
        for (plint iX = domain.x0; iX <= domain.x1; ++iX) {
            for (plint iY = domain.y0; iY <= domain.y1; ++iY) {
                T Ly1, Ly2, Ly3;
                T rho00, rho01, rho02, drhody, rho10, rhom10, drhodx, drhodt;
                Array<T, 2> u00, u01, u02, dudy, u10, um10, dudx, dudt;

                rho00 = lattice.get(iX, iY).computeDensity();
                rho01 = lattice.get(iX, iY - orientation).computeDensity();
                rho02 = lattice.get(iX, iY - 2 * orientation).computeDensity();

                lattice.get(iX, iY).computeVelocity(u00);
                lattice.get(iX, iY - orientation).computeVelocity(u01);
                lattice.get(iX, iY - 2 * orientation).computeVelocity(u02);

                rhom10 = lattice.get(iX - 1, iY).computeDensity();
                rho10 = lattice.get(iX + 1, iY).computeDensity();

                lattice.get(iX - 1, iY).computeVelocity(um10);
                lattice.get(iX + 1, iY).computeVelocity(u10);

                drhody = -orientation * fd::fwd_diff(rho00, rho01, rho02);
                dudy[0] = -orientation * fd::fwd_diff(u00[0], u01[0], u02[0]);
                dudy[1] = -orientation * fd::fwd_diff(u00[1], u01[1], u02[1]);

                drhodx = fd::ctl_diff(rho10, rhom10);
                dudx[0] = fd::ctl_diff(u10[0], um10[0]);
                dudx[1] = fd::ctl_diff(u10[1], um10[1]);

                Ly1 =
                    (orientation == -1) ? (u00[1] - cs) * (cs2 * drhody - rho00 * cs * dudy[1]) : 0;
                Ly2 = (u00[1] * orientation > 0) ? u00[1] * dudy[0] : 0;
                Ly3 =
                    (orientation == 1) ? (u00[1] + cs) * (cs2 * drhody + rho00 * cs * dudy[1]) : 0;

                drhodt = -1 / (2 * cs2) * (Ly1 + Ly3);
                dudt[0] = -Ly2;
                dudt[1] = 1 / (2 * cs * rho00) * (Ly1 - Ly3);

                drhodt -= gamma * (u00[0] * drhodx + rho00 * dudx[0]);
                dudt[0] -= gamma * (cs2 / rho00 * drhodx + u00[0] * dudx[0]);
                dudt[1] -= gamma * u00[0] * dudx[1];

                lattice.get(iX, iY).defineDensity(rho00 + drhodt);
                lattice.get(iX, iY).defineVelocity(u00 + dudt);
            }
        }
    }
}

template <
    typename T, template <typename U> class Descriptor, unsigned int direction, int orientation>
CBCFunctional2D<T, Descriptor, direction, orientation>
    *CBCFunctional2D<T, Descriptor, direction, orientation>::clone() const
{
    return new CBCFunctional2D<T, Descriptor, direction, orientation>(*this);
}

template <
    typename T, template <typename U> class Descriptor, unsigned int direction, int orientation>
void CBCFunctional2D<T, Descriptor, direction, orientation>::getTypeOfModification(
    std::vector<modif::ModifT> &modified) const
{
    modified[0] = modif::dynamicVariables;
}

template <
    typename T, template <typename U> class Descriptor, unsigned int direction, int orientation>
BlockDomain::DomainT CBCFunctional2D<T, Descriptor, direction, orientation>::appliesTo() const
{
    return BlockDomain::bulk;
}

template <typename T, template <typename U> class Descriptor, int normalX, int normalY>
void CBCCornerFunctional2D<T, Descriptor, normalX, normalY>::process(
    Box2D domain, BlockLattice2D<T, Descriptor> &lattice)
{
    T cs2 = Descriptor<T>::cs2;
    T cs = std::sqrt(Descriptor<T>::cs2);
    for (plint iX = domain.x0; iX <= domain.x1; ++iX) {
        for (plint iY = domain.y0; iY <= domain.y1; ++iY) {
            T Lx1, Lx2, Lx3, Ly1, Ly2, Ly3;
            T rho00, rho10, rho20, drhodx, rho01, rho02, drhody, drhodt;
            Array<T, 2> u00, u10, u20, dudx, u01, u02, dudy, dudt;

            rho00 = lattice.get(iX, iY).computeDensity();
            rho10 = lattice.get(iX - normalX, iY).computeDensity();
            rho20 = lattice.get(iX - 2 * normalX, iY).computeDensity();

            lattice.get(iX, iY).computeVelocity(u00);
            lattice.get(iX - normalX, iY).computeVelocity(u10);
            lattice.get(iX - 2 * normalX, iY).computeVelocity(u20);

            rho01 = lattice.get(iX, iY - normalY).computeDensity();
            rho02 = lattice.get(iX, iY - 2 * normalY).computeDensity();

            lattice.get(iX, iY - normalY).computeVelocity(u01);
            lattice.get(iX, iY - 2 * normalY).computeVelocity(u02);

            drhodx = -normalX * fd::fwd_diff(rho00, rho10, rho20);
            dudx[0] = -normalX * fd::fwd_diff(u00[0], u10[0], u20[0]);
            dudx[1] = -normalX * fd::fwd_diff(u00[1], u10[1], u20[1]);

            drhody = -normalY * fd::fwd_diff(rho00, rho01, rho02);
            dudy[0] = -normalY * fd::fwd_diff(u00[0], u01[0], u02[0]);
            dudy[1] = -normalY * fd::fwd_diff(u00[1], u01[1], u02[1]);

            Lx1 = (normalX == -1) ? (u00[0] - cs) * (cs2 * drhodx - rho00 * cs * dudx[0]) : 0;
            Lx2 = (u00[0] * normalX > 0) ? u00[0] * dudx[1] : 0;
            Lx3 = (normalX == 1) ? (u00[0] + cs) * (cs2 * drhodx + rho00 * cs * dudx[0]) : 0;

            Ly1 = (normalY == -1) ? (u00[1] - cs) * (cs2 * drhody - rho00 * cs * dudy[1]) : 0;
            Ly2 = (u00[1] * normalY > 0) ? u00[1] * dudy[0] : 0;
            Ly3 = (normalY == 1) ? (u00[1] + cs) * (cs2 * drhody + rho00 * cs * dudy[1]) : 0;

            drhodt = -1 / (2 * cs2) * (Lx1 + Lx3);
            dudt[0] = 1 / (2 * cs * rho00) * (Lx1 - Lx3);
            dudt[1] = -Lx2;

            drhodt += -1 / (2 * cs2) * (Ly1 + Ly3);
            dudt[0] += -Ly2;
            dudt[1] += 1 / (2 * cs * rho00) * (Ly1 - Ly3);

            lattice.get(iX, iY).defineDensity(rho00 + drhodt);
            lattice.get(iX, iY).defineVelocity(u00);
        }
    }
}

template <typename T, template <typename U> class Descriptor, int normalX, int normalY>
CBCCornerFunctional2D<T, Descriptor, normalX, normalY>
    *CBCCornerFunctional2D<T, Descriptor, normalX, normalY>::clone() const
{
    return new CBCCornerFunctional2D<T, Descriptor, normalX, normalY>(*this);
}

template <typename T, template <typename U> class Descriptor, int normalX, int normalY>
void CBCCornerFunctional2D<T, Descriptor, normalX, normalY>::getTypeOfModification(
    std::vector<modif::ModifT> &modified) const
{
    modified[0] = modif::dynamicVariables;
}

template <typename T, template <typename U> class Descriptor, int normalX, int normalY>
BlockDomain::DomainT CBCCornerFunctional2D<T, Descriptor, normalX, normalY>::appliesTo() const
{
    return BlockDomain::bulk;
}

}  // namespace plb

#endif  // CBC_CONDITION_2D_HH
