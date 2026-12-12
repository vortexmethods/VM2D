/*--------------------------------*- VM2D -*-----------------*---------------*\
| ##  ## ##   ##  ####  #####   |                            | Version 1.14   |
| ##  ## ### ### ##  ## ##  ##  |  VM2D: Vortex Method       | 2026/03/06     |
| ##  ## ## # ##    ##  ##  ##  |  for 2D Flow Simulation    *----------------*
|  ####  ##   ##   ##   ##  ##  |  Open Source Code                           |
|   ##   ##   ## ###### #####   |  https://www.github.com/vortexmethods/VM2D  |
|                                                                             |
| Copyright (C) 2017-2026 I. Marchevsky, K. Sokol, E. Ryatina, A. Kolganova   |
*-----------------------------------------------------------------------------*
| File name: cuLib2D.cuh                                                      |
| Info: Source code of VM2D                                                   |
|                                                                             |
| This file is part of VM2D.                                                  |
| VM2D is free software: you can redistribute it and/or modify it             |
| under the terms of the GNU General Public License as published by           |
| the Free Software Foundation, either version 3 of the License, or           |
| (at your option) any later version.                                         |
|                                                                             |
| VM2D is distributed in the hope that it will be useful, but WITHOUT         |
| ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or       |
| FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License       |
| for more details.                                                           |
|                                                                             |
| You should have received a copy of the GNU General Public License           |
| along with VM2D.  If not, see <http://www.gnu.org/licenses/>.               |
\*---------------------------------------------------------------------------*/

/*!
\file
\brief Заголовочный файл с описанием функций библиотеки VMcuda для работы с CUDA
\author Марчевский Илья Константинович
\author Сокол Ксения Сергеевна
\author Рятина Евгения Павловна
\author Колганова Александра Олеговна
\version 1.14
\date 6 марта 2026 г.
*/

#ifndef CUVELOCITYBIOTSAVART_CUH
#define CUVELOCITYBIOTSAVART_CUH

#include "Gpudefs.h"

#if defined(__CUDACC__) || defined(USE_CUDA)

#include "Vortex2D.h"


/// Возвращает число мутьтипроцессоров
int cuSelect(int dev);

void cuSetConstants(size_t pos_, size_t posR_, size_t posG_, size_t posS_, int code = 0);
void cuSetAccelCoeff(double cft_, int code = 0);
void cuSetCollapseCoeff(double pos_, double refLength_, int code = 0);
void cuSetMaxGamma(double gam_, int code = 0);
void cuSetSchemeSwitcher(int schemeSwitcher_, int code);
void cuSetCurrentStep(int currentStep_, int code);

void cuCheckError(int code);

void cuReserveDevMem(void*& ptr, size_t nBytes, int code = 0);
void cuClearWakeMem(size_t new_n, double* dev_ptr, int code = 0);
void cuCopyWakeToDev(size_t n, const Vortex2D* host_src, double* dev_ptr, int code = 0);
void cuCopyWakeToDevAsync(size_t n, const Vortex2D* host_src, double* dev_ptr, int code = 0);

void cuCopyFixedArray(void* dev_ptr, void* host_src, size_t nBytes, int code = 0);
void cuCopyFixedArrayPoint2D(double* dev_ptr, const Point2D* host_src, size_t npts, int code = 0);
void cuCopyFixedArrayPoint4D(double* dev_ptr, const Point2D* host_src, size_t npts, int code = 0);
void cuCopyFixedArrayPoint6D(double* dev_ptr, const Point2D* host_src, size_t npts, int code = 0);

void cuCopyMemFromDev(void* host_ptr, void* dev_ptr, size_t nBytes, int code = 0);
void cuDeleteFromDev(void* devPtr, int code = 0);

////////////////////////////////////////////////////////////////
void cuCalculateConvVeloWake(size_t npt, double* pt, size_t nvt, double* vt, size_t nsr, double* sr, size_t nAfls, size_t* nVtxs, double** ptrVtxs, double* vel, double* rd, bool calcVelo, bool calcRadius, double coefEpsAst);
void cuCalculateConvVeloWakeFromVirtual(size_t npt, double* pt, size_t npnl, double* r, double* freegamma, double* freegammalin, double* attgamma, double* attgammalin, double* attsource, double* attsourcelin, double* vel);

void cuCalculateDiffVeloWake(size_t npt, double* pt, size_t nvt, double* vt, double* i1, double* i2, double* rd, double minRad);
void cuCalculateDiffVeloWakeNBR(size_t npt, double* pt, size_t nvt, double* vt, float* i1, float* i2, double* rd, double minRad, int* start, int* count, int* idx);
void cuCalculateDiffVeloWakeFromPanels(size_t npt, double* pt, size_t npnl, double* r, double* freegamma, double* freegammalin, double* i1, double* i2, double* rd, double minRad);

void cuCalculateSurfDiffVeloWake(size_t npt, double* pt, size_t nvt, double* vt, double* i0, double* i3, double* rd, double* meanEps, double minRd, double* visstr);
void cuCalculateSurfDiffVeloWakeOptimized(size_t npt, double* pt, int nIndex, int* indexForI0I3_dev, int nClosestPan, int * range1_dev, int * range2_dev, size_t nvt, double* vt, double* i0, double* i3, double* rd, double* meanEps, double minRd, double* visstr);


void cuCalculateRhs(size_t npt, double* pt, size_t nvt, double* vt, size_t nsr, double* sr, double* rhs, double* rhsLin);
void cuCalculatePairs(size_t npt, double* pt, int* mesh, int* nei, double meshStep, double epsCol2, int type);
void cuCalculatePairsClosestNeib(size_t npt, double* pt, int* mesh, int* nei, double meshStep, double epsCol2, int type);

void cuCalculatePressure(size_t npt, double* pt, size_t nvt, double* vt, double V0x, double V0y, double* vtxVel, double* vtxDiffVel, \
	size_t npnl, double* rpnl, double* freegamma, double* attgamma, double* attsource, double* devOldVortexSheet, double* devOldSourceSheet, \
	double* devGammaThroughIntensity, double* pressure, bool contributionWake, bool contributionPnls);


void cuCalcMulGammaVel(size_t nvt, double* vt, double V0x, double V0y, double* vtxVel, double* vtxDiffVel, double* gVx, double* gVy);

//void cuTEST(const std::string& str);

void cuAlloc(void** ptr, size_t numBytes);
void cuDalloc(void* ptr);


void cuInverseMatrix(int n, double* matrPtr, double* invMatrPtr);

#endif

#endif
