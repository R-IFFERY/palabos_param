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
 * Non-Reflecting boundary conditions -- generic implementation.
 */

#ifndef CBC_CONDITION_3D_HH
#define CBC_CONDITION_3D_HH

#include "boundaryCondition/CBCCondition3D.h"
#include "core/dynamicsIdentifiers.h"
#include "latticeBoltzmann/indexTemplates.h"

namespace plb {

/*
 * Reference Paper:
 * Heubes, D., Bartel, A., & Ehrhardt, M. (2014). Characteristic boundary conditions in the lattice
 * Boltzmann method for fluid and gas dynamics. Journal of Computational and Applied Mathematics,
 * 262, 51–61. https://doi.org/10.1016/j.cam.2013.09.019
 */

template <
    typename T, template <typename U> class Descriptor, unsigned int direction, int orientation>
void CBCFunctional3D<T, Descriptor, direction, orientation>::process(
    Box3D domain, BlockLattice3D<T, Descriptor> &lattice)
{
    T cs2 = Descriptor<T>::cs2;
    T cs = std::sqrt(Descriptor<T>::cs2);
    // The gamma correction is obselete, becasue the tangential derivative cannot be calculated
    // accurately due to the point-by-point update of populations on the boundary..
    // T gamma = 0.75;
    // for mix LODI and Thompson method (Section 3.3)

    T Lx1, Lx2, Lx3, Lx4;

    // normal direction
    T rho[3], drhodi[3], drhodt;  // drhodi is the derivative of rho in direction i
    Array<T, 3> u[3], dudi[3], dudt;

    // tangential direction
    plint td1, td2;
    // Array<T, 2> rhoT[2];
    // // rhoT[0] is the density in the first tangential direction, rhoT[1] is the density in the
    // second tangential direction
    // // rhoT[0][0] is the density of the smaller index, rhoT[0][1] is the density of the larger
    // index Array<Array<T, 3>, 2> uT[2];
    // // uT[0] is the velocity in the first tangential direction, uT[1] is the velocity in the
    // second tangential direction
    // // uT[0][0] is the velocity of the smaller index, uT[0][1] is the velocity of the larger
    // index

    // index offset for directions
    plint xo[2], yo[2], zo[2];
    [[maybe_unused]] plint xt[2], yt[2], zt[2];

    // switch for directions
    switch (direction) {
    case 0:
        xo[0] = orientation;
        xo[1] = 2 * orientation;
        yo[0] = 0;
        yo[1] = 0;
        zo[0] = 0;
        zo[1] = 0;
        xt[0] = 0;
        xt[1] = 0;
        yt[0] = 1;
        yt[1] = 0;
        zt[0] = 0;
        zt[1] = 1;
        td1 = 1;
        td2 = 2;
        break;
    case 1:
        xo[0] = 0;
        xo[1] = 0;
        yo[0] = orientation;
        yo[1] = 2 * orientation;
        zo[0] = 0;
        zo[1] = 0;
        xt[0] = 1;
        xt[1] = 0;
        yt[0] = 0;
        yt[1] = 0;
        zt[0] = 0;
        zt[1] = 1;
        td1 = 0;
        td2 = 2;
        break;
    case 2:
        xo[0] = 0;
        xo[1] = 0;
        yo[0] = 0;
        yo[1] = 0;
        zo[0] = orientation;
        zo[1] = 2 * orientation;
        xt[0] = 1;
        xt[1] = 0;
        yt[0] = 0;
        yt[1] = 1;
        zt[0] = 0;
        zt[1] = 0;
        td1 = 0;
        td2 = 1;
        break;
    default:
        pcerr << "Error: direction must be 0, 1 or 2." << std::endl;
        break;
    }

    for (plint iX = domain.x0; iX <= domain.x1; ++iX) {
        for (plint iY = domain.y0; iY <= domain.y1; ++iY) {
            for (plint iZ = domain.z0; iZ <= domain.z1; ++iZ) {
                // get density and velocity in normal direction
                rho[0] = lattice.get(iX, iY, iZ).computeDensity();
                lattice.get(iX, iY, iZ).computeVelocity(u[0]);

                rho[1] = lattice.get(iX - xo[0], iY - yo[0], iZ - zo[0]).computeDensity();
                lattice.get(iX - xo[0], iY - yo[0], iZ - zo[0]).computeVelocity(u[1]);

                rho[2] = lattice.get(iX - xo[1], iY - yo[1], iZ - zo[1]).computeDensity();
                lattice.get(iX - xo[1], iY - yo[1], iZ - zo[1]).computeVelocity(u[2]);

                // // get density and velocity in tangential direction
                // rhoT[0][0] = lattice.get(iX - xt[0], iY - yt[0], iZ - zt[0]).computeDensity();
                // lattice.get(iX - xt[0], iY - yt[0], iZ - zt[0]).computeVelocity(uT[0][0]);
                //
                // rhoT[0][1] = lattice.get(iX + xt[0], iY + yt[0], iZ + zt[0]).computeDensity();
                // lattice.get(iX + xt[0], iY + yt[0], iZ + zt[0]).computeVelocity(uT[0][1]);
                //
                // rhoT[1][0] = lattice.get(iX - xt[1], iY - yt[1], iZ - zt[1]).computeDensity();
                // lattice.get(iX - xt[1], iY - yt[1], iZ - zt[1]).computeVelocity(uT[1][0]);
                //
                // rhoT[1][1] = lattice.get(iX + xt[1], iY + yt[1], iZ + zt[1]).computeDensity();
                // lattice.get(iX + xt[1], iY + yt[1], iZ + zt[1]).computeVelocity(uT[1][1]);

                // compute derivatives in normal direction
                drhodi[direction] = -orientation * fd::fwd_diff(rho[0], rho[1], rho[2]);
                dudi[direction][0] = -orientation * fd::fwd_diff(u[0][0], u[1][0], u[2][0]);
                dudi[direction][1] = -orientation * fd::fwd_diff(u[0][1], u[1][1], u[2][1]);
                dudi[direction][2] = -orientation * fd::fwd_diff(u[0][2], u[1][2], u[2][2]);

                // // compute derivatives in tangential direction
                // drhodi[td1] = fd::ctl_diff(rhoT[0][1], rhoT[0][0]);
                // drhodi[td2] = fd::ctl_diff(rhoT[1][1], rhoT[1][0]);
                // dudi[td1][0] = fd::ctl_diff(uT[0][1][0], uT[0][0][0]);
                // dudi[td1][1] = fd::ctl_diff(uT[0][1][1], uT[0][0][1]);
                // dudi[td1][2] = fd::ctl_diff(uT[0][1][2], uT[0][0][2]);
                // dudi[td2][0] = fd::ctl_diff(uT[1][1][0], uT[1][0][0]);
                // dudi[td2][1] = fd::ctl_diff(uT[1][1][1], uT[1][0][1]);
                // dudi[td2][2] = fd::ctl_diff(uT[1][1][2], uT[1][0][2]);

                // compute wave amplitude variations
                Lx1 =
                    (orientation == -1)
                        ? (u[0][direction] - cs)
                              * (cs2 * drhodi[direction] - cs * rho[0] * dudi[direction][direction])
                        : 0;
                Lx2 = (u[0][direction] * orientation > 0) ? u[0][direction] * dudi[direction][td1]
                                                          : 0;
                Lx3 = (u[0][direction] * orientation > 0) ? u[0][direction] * dudi[direction][td2]
                                                          : 0;
                Lx4 =
                    (orientation == 1)
                        ? (u[0][direction] + cs)
                              * (cs2 * drhodi[direction] + cs * rho[0] * dudi[direction][direction])
                        : 0;

                // compute time derivative
                drhodt = -1 / (2 * cs2) * (Lx1 + Lx4);
                dudt[direction] = 1 / (2 * cs2 * rho[0]) * (Lx1 - Lx4);
                dudt[td1] = -Lx2;
                dudt[td2] = -Lx3;

                // // add modified Thompson method
                // drhodt -= gamma * (u[0][td1] * drhodi[td1] + u[0][td2] * drhodi[td2] + rho[0] *
                // (dudi[td1][td1] + dudi[td1][td2])); dudt[direction] -= gamma * (u[0][td1] *
                // dudi[td1][direction] + u[0][td2] * dudi[td2][direction]); dudt[td1] -= gamma *
                // (u[0][td1] * dudi[td1][td1] + u[0][td2] * dudi[td2][td1] + cs2/rho[0] *
                // drhodi[td1]); dudt[td2] -= gamma * (u[0][td1] * dudi[td1][td2] + u[0][td2] *
                // dudi[td2][td2] + cs2/rho[0] * drhodi[td2]);

                // update distribution functions
                lattice.get(iX, iY, iZ).defineDensity(rho[0] + drhodt);
                lattice.get(iX, iY, iZ).defineVelocity(u[0] + dudt);
            }
        }
    }
}

template <
    typename T, template <typename U> class Descriptor, unsigned int direction, int orientation>
CBCFunctional3D<T, Descriptor, direction, orientation> *
    CBCFunctional3D<T, Descriptor, direction, orientation>::clone() const
{
    return new CBCFunctional3D<T, Descriptor, direction, orientation>(*this);
}

template <
    typename T, template <typename U> class Descriptor, unsigned int direction, int orientation>
void CBCFunctional3D<T, Descriptor, direction, orientation>::getTypeOfModification(
    std::vector<modif::ModifT> &modified) const
{
    modified[0] = modif::dynamicVariables;
}

template <
    typename T, template <typename U> class Descriptor, unsigned int direction, int orientation>
BlockDomain::DomainT CBCFunctional3D<T, Descriptor, direction, orientation>::appliesTo() const
{
    return BlockDomain::bulk;
}

template <typename T, template <typename U> class Descriptor, int normalX, int normalY, int normalZ>
void CBCInterpFunctional3D<T, Descriptor, normalX, normalY, normalZ>::process(
    Box3D domain, BlockLattice3D<T, Descriptor> &lattice)
{
    int normal[3] = {normalX, normalY, normalZ};
    int count = abs(normal[0]) + abs(normal[1]) + abs(normal[2]);
    double factor = 1.0 / count;
    for (plint iX = domain.x0; iX <= domain.x1; ++iX) {
        for (plint iY = domain.y0; iY <= domain.y1; ++iY) {
            for (plint iZ = domain.z0; iZ <= domain.z1; ++iZ) {
                T rhoInterp = 0;
                Array<T, 3> uInterp {0, 0, 0};
                for (int i = 0; i < 3; ++i) {
                    int dir[3] = {0, 0, 0};
                    if (normal[i] != 0) {
                        dir[i] = normal[i];
                        T rho1 =
                            lattice.get(iX - dir[0], iY - dir[1], iZ - dir[2]).computeDensity();
                        T rho2 = lattice.get(iX - 2 * dir[0], iY - 2 * dir[1], iZ - 2 * dir[2])
                                     .computeDensity();
                        rhoInterp += fd::linearInterpolate(rho1, rho2, (T)-1);
                        Array<T, 3> u1;
                        lattice.get(iX - dir[0], iY - dir[1], iZ - dir[2]).computeVelocity(u1);
                        Array<T, 3> u2;
                        lattice.get(iX - 2 * dir[0], iY - 2 * dir[1], iZ - 2 * dir[2])
                            .computeVelocity(u2);
                        for (int j = 0; j < 3; ++j) {
                            uInterp[j] += fd::linearInterpolate(u1[j], u2[j], (T)-1);
                        }
                    }
                }

                rhoInterp *= factor;
                uInterp *= factor;

                // update distribution functions
                lattice.get(iX, iY, iZ).defineDensity(rhoInterp);
                lattice.get(iX, iY, iZ).defineVelocity(uInterp);
            }
        }
    }
}

template <typename T, template <typename U> class Descriptor, int normalX, int normalY, int normalZ>
CBCInterpFunctional3D<T, Descriptor, normalX, normalY, normalZ> *
    CBCInterpFunctional3D<T, Descriptor, normalX, normalY, normalZ>::clone() const
{
    return new CBCInterpFunctional3D<T, Descriptor, normalX, normalY, normalZ>(*this);
}

template <typename T, template <typename U> class Descriptor, int normalX, int normalY, int normalZ>
void CBCInterpFunctional3D<T, Descriptor, normalX, normalY, normalZ>::getTypeOfModification(
    std::vector<modif::ModifT> &modified) const
{
    modified[0] = modif::dynamicVariables;
}

template <typename T, template <typename U> class Descriptor, int normalX, int normalY, int normalZ>
BlockDomain::DomainT CBCInterpFunctional3D<T, Descriptor, normalX, normalY, normalZ>::appliesTo()
    const
{
    return BlockDomain::bulk;
}

}  // namespace plb

#endif  // CBC_CONDITION_3D_HH
