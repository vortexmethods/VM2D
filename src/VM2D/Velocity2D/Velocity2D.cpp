/*--------------------------------*- VM2D -*-----------------*---------------*\
| ##  ## ##   ##  ####  #####   |                            | Version 1.14   |
| ##  ## ### ### ##  ## ##  ##  |  VM2D: Vortex Method       | 2026/03/06     |
| ##  ## ## # ##    ##  ##  ##  |  for 2D Flow Simulation    *----------------*
|  ####  ##   ##   ##   ##  ##  |  Open Source Code                           |
|   ##   ##   ## ###### #####   |  https://www.github.com/vortexmethods/VM2D  |
|                                                                             |
| Copyright (C) 2017-2026 I. Marchevsky, K. Sokol, E. Ryatina, A. Kolganova   |
*-----------------------------------------------------------------------------*
| File name: Velocity2D.cpp                                                   |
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
\brief Файл кода с описанием класса Velocity
\author Марчевский Илья Константинович
\author Сокол Ксения Сергеевна
\author Рятина Евгения Павловна
\author Колганова Александра Олеговна
\version 1.14
\date 6 марта 2026 г.
*/ 

#include "Velocity2D.h"

#include "Airfoil2D.h"
#include "Boundary2D.h"
#include "MeasureVP2D.h"
#include "Mechanics2D.h"
#include "StreamParser.h"
#include "Wake2D.h"
#include "World2D.h"
#include "Gmres2D.h"

#include "cpuNeighborTree.h"
#include "CloseNeighbors.cuh"


// Fast Multipole Method
#ifdef USE_FMM
#include "multipole.h"
#include "multipole3d.h"
#include "special_functions.h"
#endif

using namespace VM2D;


//Вычисление диффузионных скоростей вихрей и виртуальных вихрей в вихревом следе
void Velocity::CalcDiffVeloI1I2()
{	
	//VMlib::vmTimer T12_1, T12_2, T12_3, T12_4;
	
	// !!! пелена на пелену
#if (defined(__CUDACC__) || defined(USE_CUDA)) && (defined(CU_I1I2))		
	if (W.getPassport().numericalSchemes.velocityComputation.second == 0)
		GPUCalcDiffVeloI1I2ToSetOfPointsFromWake(W.getWake(), wakeVortexesParams.epsastWake, W.getWake(), wakeVortexesParams.I1, wakeVortexesParams.I2);
	else
	{
		Point2D wakeRMin, wakeRMax;
		cudaMemcpy(&wakeRMin, W.getCuda().inflTreeWake->minrD, 2 * sizeof(double), cudaMemcpyDeviceToHost);
		cudaMemcpy(&wakeRMax, W.getCuda().inflTreeWake->maxrD, 2 * sizeof(double), cudaMemcpyDeviceToHost);

		nbr::Domain domExist{ wakeRMin[0], wakeRMin[1], wakeRMax[0], wakeRMax[1] };

		W.getNonConstCuda().gpuNeibSearcher.setDomain(domExist);

		//gpu.setWalls(walls);

		/*
		nbr::Params p;
		p.criterion = nbr::Criterion::OwnRadius;
		p.output = nbr::Output::StartCount;
		p.useWalls = false;
		nbr::NeighborView v;
		//gpu.run(dP, n, p);  // прогрев и выделение памяти
		//cudaDeviceSynchronize();
		T12_1.start();
		v = W.getNonConstCuda().gpuNeibSearcher.run((const nbr::Particle*)W.getWake().devVtxPtr, W.getWake().devRadPtr, 6.0, (int)W.getWake().vtx.size(), p);
		T12_1.stop();
		//cudaDeviceSynchronize();

		T12_2.start();
		GPUCalcDiffVeloI1I2ToSetOfPointsFromWakeNBRfloat(W.getWake(), wakeVortexesParams.epsastWake, W.getWake(), wakeVortexesParams.I1, wakeVortexesParams.I2, (int*)v.start, (int*)v.count, (int*)v.idx);
		T12_2.stop();
		//GPUDiffVeloFAST(wakeVortexesParams.epsastWake, wakeVortexesParams.I1, wakeVortexesParams.I2);
		//*/

		//*
		nbr::Params p;
		p.criterion = nbr::Criterion::OwnRadius;
		p.output = nbr::Output::Density;
		p.useWalls = false;
		nbr::NeighborView v;
		//gpu.run(dP, n, p);  // прогрев и выделение памяти
		//cudaDeviceSynchronize();
		//T12_1.start();
		v = W.getNonConstCuda().gpuNeibSearcher.run((const nbr::Particle*)W.getWake().devVtxPtr, W.getWake().devRadPtr, 6.0, (int)W.getWake().vtx.size(), p);
		//T12_1.stop();
		
		//T12_2.start();
		GPUCalcDiffVeloI1I2ToSetOfPointsFromWakeNBRfloatJustRead(W.getWake(), wakeVortexesParams.epsastWake, W.getWake(), wakeVortexesParams.I1, wakeVortexesParams.I2, (float*)v.i1, (float2*)v.i2);	
		//T12_2.stop();
		//*/
	}
#else

	//CalcDiffVeloI1I2ToWakeFromWake(W.getWake(), wakeVortexesParams.epsastWake, W.getWake(), wakeVortexesParams.I1, wakeVortexesParams.I2);	
    //
    // KFU
	//T12_1.start();
	if (W.getPassport().numericalSchemes.velocityComputation.second == 0)
		CalcDiffVeloI1I2ToWakeFromWake(W.getWake(), wakeVortexesParams.epsastWake, W.getWake(), wakeVortexesParams.I1, wakeVortexesParams.I2);	
	else
		CalcDiffVeloI1I2ToWakeFromWakeFast(W.getWake(), wakeVortexesParams.epsastWake, wakeVortexesParams.I1, wakeVortexesParams.I2);
	//T12_1.stop();
#endif


	//double maxD1 = 0.0;
	//for (int s = 0; s < I1new.size(); ++s)
	//	maxD1 = std::max(maxD1, fabs(I1new[s] - wakeVortexesParams.I1[s]));
	//std::cout << "maxD1 = " << maxD1 << std::endl;

	//T12_3.start();
	for (size_t bou = 0; bou < W.getNumberOfBoundary(); ++bou)
	{
		//не нужно, т.к. сделано выше перед началом вычисления скоростей
		//W.getNonConstBoundary(bou).virtualWake.WakeSynchronize();
		
		
	//виртуальные на границе на след
#if (defined(__CUDACC__) || defined(USE_CUDA)) && (defined(CU_I1I2))				
		GPUCalcDiffVeloI1I2ToSetOfPointsFromSheets(W.getWake(), wakeVortexesParams.epsastWake, W.getBoundary(bou), wakeVortexesParams.I1, wakeVortexesParams.I2);
#else			
		CalcDiffVeloI1I2ToWakeFromSheets(W.getWake(), wakeVortexesParams.epsastWake, W.getBoundary(bou), wakeVortexesParams.I1, wakeVortexesParams.I2);
#endif			
	} //for bou
	//T12_3.stop();

	Point2D I2;
	double I1;
	
	//T12_4.start();
#pragma omp parallel for private(I1, I2)
	for (int vt = 0; vt < (int)wakeVortexesParams.diffVelo.size(); ++vt)
	{
		I2 = wakeVortexesParams.I2[vt];
		I1 = wakeVortexesParams.I1[vt];

		if (fabs(I1) < 1.e-8)
			wakeVortexesParams.diffVelo[vt] = { 0.0, 0.0 };
		else
#ifdef SIGMA_MODEL			
			wakeVortexesParams.diffVelo[vt] = I2 * (2.0 / I1);	//nu добавится позже в CalcDiffVelo
#else
			wakeVortexesParams.diffVelo[vt] = I2 * (1.0 / (I1 * std::max(wakeVortexesParams.epsastWake[vt], W.getPassport().wakeDiscretizationProperties.getMinEpsAst())));
#endif
	}	
	//T12_4.stop();

#ifdef SIGMA_MODEL
	//CalcDeltaGammaSigmaModel();
	CalcDeltaGammaSigmaModelFast();
#endif

	//std::cout << "Diff12: " << T12_1.duration() << " " << T12_2.duration() << " " << T12_3.duration() << " " << T12_4.duration() << "\n";
}//CalcDiffVeloI1I2()


void Velocity::CalcDiffVeloI0I3()
{
	//VMlib::vmTimer T03_1, T03_2, T03_3;

	//T03_1.start();

	for (size_t afl = 0; afl < W.getNumberOfAirfoil(); ++afl)
	{
#if (defined(__CUDACC__) || defined(USE_CUDA)) && (defined(CU_I0I3))
		W.getNonConstAirfoil(afl).GPUGetDiffVelocityI0I3ToSetOfPointsAndViscousStresses(wakeVortexesParams.epsastWake, wakeVortexesParams.I0, wakeVortexesParams.I3);
#else
		W.getNonConstAirfoil(afl).GetDiffVelocityI0I3ToSetOfPointsAndViscousStresses(W.getWake(), wakeVortexesParams.epsastWake, wakeVortexesParams.I0, wakeVortexesParams.I3);
#endif
	}	

	//T03_1.stop();
	

	//Слагаемое, связанное с движением стенки: t_tau = mu * (omega_w + 2 n * dU_w/ds),
	//dU_w/ds на панели j --- (V_{j+1} - V_j) / len[j]; для вращения тела как целого оно дает поправку -2 mu Omega
	//T03_2.start();
	for (size_t afl = 0; afl < W.getNumberOfAirfoil(); ++afl)
	{
		auto& A = W.getNonConstAirfoil(afl);
		for (size_t j = 0; j < A.getNumberOfPanels(); ++j)		
			A.viscousStress[j] += 2.0 * (A.nrm[j] & (A.getV(j + 1) - A.getV(j)));		
	}
	//T03_2.stop();

	//влияние поверхности
	//T03_3.start();
	Point2D I3;
	double I0;

	double domrad = 0.0;

#pragma omp parallel for private(I0, I3, domrad)
	for (int vt = 0; vt < (int)wakeVortexesParams.diffVelo.size(); ++vt)
	{
		domrad = std::max(wakeVortexesParams.epsastWake[vt], W.getPassport().wakeDiscretizationProperties.getMinEpsAst());

		wakeVortexesParams.I0[vt] *= domrad;
#ifdef SIGMA_MODEL
		wakeVortexesParams.I0[vt] += PI * sqr(domrad);
#else
		wakeVortexesParams.I0[vt] += DPI * sqr(domrad);
#endif	

		I3 = wakeVortexesParams.I3[vt];
		I0 = wakeVortexesParams.I0[vt];
		
		if (fabs(I0) > 1.e-8)
			wakeVortexesParams.diffVelo[vt] += I3 * (1.0 / I0);		
	}
	//T03_3.stop();

	//std::cout << "Diff03: " << T03_1.duration() << " " << T03_2.duration() << " " << T03_3.duration() << "\n";
}//CalcDiffVeloI0I3()


void Velocity::LimitDiffVelo(std::vector<Point2D>& diffVel)
{
	for (size_t i = 0; i < diffVel.size(); ++i)
	{
		Point2D& diffV = diffVel[i];		
		
		if (diffV.length() > 1.5 * W.getPassport().physicalProperties.vRef)
			diffV.normalize(1.5 * W.getPassport().physicalProperties.vRef);
	}
}

// Вычисление диффузионных скоростей
void Velocity::CalcDiffVelo()
{
	W.getTimers().start("DiffVel");

	if (W.getPassport().physicalProperties.nu > 0.0)
	{
		//VMlib::vmTimer D1, D2, D3, D4, D5;
		
		//D1.start();
		CalcDiffVeloI1I2();
		//D1.stop();

		//D2.start();
		CalcDiffVeloI0I3();
		//D2.stop();

		//D3.start();
		for (Point2D& diffV : wakeVortexesParams.diffVelo)
			diffV *= W.getPassport().physicalProperties.nu;

		//контроль застрелов диффузионной скорости		
		LimitDiffVelo(wakeVortexesParams.diffVelo);
		//D3.stop();

		//D4.start();
		for (size_t afl = 0; afl < W.getNumberOfAirfoil(); ++afl)
			for (size_t i = 0; i < W.getAirfoil(afl).viscousStress.size(); ++i)
				W.getNonConstAirfoil(afl).viscousStress[i] *= W.getPassport().physicalProperties.nu;

		//SaveVisStress();
		//D4.stop();

		//D5.start();
		//Заполнение структуры данных виртуальных вихрей
		size_t nVirtVortices = 0;
		for (size_t bou = 0; bou < W.getNumberOfBoundary(); ++bou)
			nVirtVortices += W.getBoundary(bou).virtualWake.vtx.size();

		size_t counter = wakeVortexesParams.convVelo.size() - nVirtVortices;

		for (size_t bou = 0; bou < W.getNumberOfBoundary(); ++bou)
			for (size_t v = 0; v < W.getBoundary(bou).virtualWake.vtx.size(); ++v)
			{			
				virtualVortexesParams[bou].diffVelo[v] = wakeVortexesParams.diffVelo[counter];
				virtualVortexesParams[bou].I0[v] = wakeVortexesParams.I0[counter];
				virtualVortexesParams[bou].I1[v] = wakeVortexesParams.I1[counter];
				virtualVortexesParams[bou].I2[v] = wakeVortexesParams.I2[counter];
				virtualVortexesParams[bou].I3[v] = wakeVortexesParams.I3[counter];				
				++counter;
			}	
		//D5.stop();

		//std::cout << "Diff: " << D1.duration() << " " << D2.duration() << " " << D3.duration() << " " 
		//	<< D4.duration() << " " << D5.duration() << "\n";

	}
	W.getTimers().stop("DiffVel");

}// CalcDiffVelo()


//Вычисление числителей и знаменателей диффузионных скоростей в заданном наборе точек
void Velocity::CalcDiffVeloI1I2ToSetOfPointsFromWake(const WakeDataBase& pointsDb, const std::vector<double>& domainRadius, const WakeDataBase& vorticesDb, std::vector<double>& I1, std::vector<Point2D>& I2)
{

	/// \todo Понять природу магической константы 8.0 и синхронизировать с GPU
#ifdef SIGMA_MODEL
	const double magicConst = 3.0;
#else
	const double magicConst = 8.0;
#endif

	std::vector<double> selfI1(pointsDb.vtx.size(), 0.0);
	std::vector<Point2D> selfI2(pointsDb.vtx.size(), { 0.0, 0.0 });	

#ifdef SIGMA_MODEL
	// domainRadius[j] - радиус j-го вихря
	const double minEps = W.getPassport().wakeDiscretizationProperties.getMinEpsAst();
#endif

#pragma warning (push)
#pragma warning (disable: 4101)
	//Локальные переменные для цикла
	Point2D Rij;
	double rij, expr;
	double diffRadius, domRad;
	double left;
	double right;
	double posJx;

#pragma warning (pop)

#ifdef SIGMA_MODEL
#pragma omp parallel for default(none) shared(selfI1, selfI2, domainRadius, vorticesDb, pointsDb, minEps, magicConst) private(Rij, rij, expr, diffRadius, domRad, left, right, posJx)
#else
#pragma omp parallel for default(none) shared(selfI1, selfI2, domainRadius, vorticesDb, pointsDb, magicConst) private(Rij, rij, expr, diffRadius, domRad, left, right, posJx)
#endif
	for (int i = 0; i < pointsDb.vtx.size(); ++i)
	{
		const Vortex2D& vtxI = pointsDb.vtx[i];

		domRad = std::max(domainRadius[i], W.getPassport().wakeDiscretizationProperties.getMinEpsAst());

		diffRadius = magicConst * domRad;

		left = vtxI.r()[0] - diffRadius;
		right = vtxI.r()[0] + diffRadius;

		for (size_t j = 0; j < vorticesDb.vtx.size(); ++j)
		{
			const Vortex2D& vtxJ = vorticesDb.vtx[j];
			posJx = vtxJ.r()[0];

			if ((left < posJx) && (posJx < right))
			{
				Rij = vtxI.r() - vtxJ.r();
				rij = Rij.length();
#ifdef SIGMA_MODEL
				// e_ij = eps_i + eps_j; I1 = sigma_i = sum_j W_ij, I2 = sum_j W_ij (r_i - r_j) / e_ij^2
				double eij = 0.5 * (domRad + std::max(domainRadius[j], minEps));
				if (rij < magicConst * eij)
				{
					expr = exp(-sqr(rij / eij)) / (PI * sqr(eij));
					selfI1[i] += expr;
					selfI2[i] += (expr / sqr(eij)) * Rij;
				}
#else
				if (rij < diffRadius && rij > 1.e-10)
				{
					expr = exp(-rij / domRad);
					selfI2[i] += (vtxJ.g()* expr / rij) * Rij;
					selfI1[i] += vtxJ.g()*expr;
				}
#endif
			}//if (left < posJx < right)
		}//for j
	} // for r


	for (size_t i = 0; i < I1.size(); ++i)
	{
		I1[i] += selfI1[i];
		I2[i] += selfI2[i];
	}
}//CalcDiffVeloI1I2ToSetOfPointsFromWake(...)

#ifdef SIGMA_MODEL
// dGamma_i/dt = 2 nu sum_j (Gamma_j - Gamma_i)(s_i + s_j) W_ij / e_ij^2,  s_i = 1 / sigma_i = 1 / I1_i
void Velocity::CalcDeltaGammaSigmaModel()
{
	const double magicConst = 3.0;
	
	const std::vector<Vortex2D>& vtx = W.getWake().vtx;
	const std::vector<double>& eps = wakeVortexesParams.epsastWake;
	const std::vector<double>& I1 = wakeVortexesParams.I1;
	const double minEps = W.getPassport().wakeDiscretizationProperties.getMinEpsAst();
	const double nu = W.getPassport().physicalProperties.nu;
	const double dt = W.getPassport().timeDiscretizationProperties.dt;

	wakeVortexesParams.dGamma.assign(vtx.size(), 0.0);

#pragma omp parallel 
	{
		std::vector<double> dG_loc(vtx.size(), 0.0);

#pragma omp for
		for (int i = 0; i < (int)vtx.size(); ++i)
		{
			const double epsI = std::max(eps[i], minEps);
			double sum = 0.0;
			for (size_t j = i+1; j < vtx.size(); ++j)
			{
				//if ((int)j == i)
				//	continue;	//вклад j = i нулевой

				const double eij = 0.5 * (epsI + std::max(eps[j], minEps));
				const double eij2 = sqr(eij);
				const double rij2 = (vtx[i].r() - vtx[j].r()).length2();
				if (rij2 < sqr(magicConst) * eij2)
				{
					const double Wij = exp(-rij2 / eij2) / (PI * eij2);
					sum = (vtx[j].g() - vtx[i].g()) * (1.0 / I1[i] + 1.0 / I1[j]) * Wij / eij2;
					
					//if ((fabs(sum * dt) < 0.5 * vtx[j].g()) && (fabs(sum * dt) < 0.5 * vtx[i].g()))
					//{
						dG_loc[i] += sum;
						dG_loc[j] -= sum;
					//}
				}
			}
			//wakeVortexesParams.dGamma[i] = 2.0 * nu * sum;
		}

#pragma omp critical
		{
			for (int i = 0; i < (int)vtx.size(); ++i)
				wakeVortexesParams.dGamma[i] += dG_loc[i];
		}
	}

#pragma omp parallel for
	for (int i = 0; i < (int)vtx.size(); ++i)
		wakeVortexesParams.dGamma[i] *= 2.0 * nu;

}//CalcDeltaGammaSigmaModel()
#endif


//KFU
//Быстрый расчет числителей и знаменателей диффузионных скоростей вихрей следа от вихрей этого же следа
void Velocity::CalcDiffVeloI1I2ToWakeFromWakeFast(const WakeDataBase& wakeDb, const std::vector<double>& domainRadius, std::vector<double>& I1, std::vector<Point2D>& I2)
{

	/// \todo Понять природу магической константы 8.0 и синхронизировать с GPU
#ifdef SIGMA_MODEL
	const double magicConst = 3.0;
#else
	const double magicConst = 8.0;
#endif

	const std::vector<Vortex2D>& vtx = wakeDb.vtx;
	const int n = (int)vtx.size();
	const double minEpsAst = W.getPassport().wakeDiscretizationProperties.getMinEpsAst();

	NeighborTree tree;
	tree.Build(n, [&vtx](int i) -> const Point2D& { return vtx[i].r(); });

	std::vector<double> gSorted(n);
#ifdef SIGMA_MODEL	
	std::vector<double> epsSorted(n);
#endif

#pragma omp parallel for
	for (int k = 0; k < n; ++k)
	{
		gSorted[k] = vtx[tree.idx[k]].g();
#ifdef SIGMA_MODEL	
		epsSorted[k] = domainRadius[tree.idx[k]];
#endif
	}

#pragma omp parallel
	{
		std::vector<int> cand;
		cand.reserve(256);

#pragma omp for schedule(dynamic, 4)
		for (int leaf = 0; leaf < tree.nLeaves; ++leaf)
		{
			/// \todo Понять природу магической константы magicConst и синхронизировать с GPU (см. CalcDiffVeloI1I2ToSetOfPointsFromWake)
			double maxDiffRadius = 0.0;
			for (int k = tree.LeafBegin(leaf); k < tree.LeafEnd(leaf); ++k)
				maxDiffRadius = std::max(maxDiffRadius, magicConst * std::max(domainRadius[tree.idx[k]], minEpsAst));

			tree.CollectLeaves(tree.LeafBox(leaf), maxDiffRadius, cand);

			for (int k = tree.LeafBegin(leaf); k < tree.LeafEnd(leaf); ++k)
			{
				const int i = tree.idx[k];
				const Point2D& posI = tree.pos[k];
				const double domRad = std::max(domainRadius[i], minEpsAst);
				const double iDomRad = 1.0 / domRad;
				const double diffRadius2 = sqr(magicConst * domRad);

				double selfI1 = 0.0;
				Point2D selfI2 = { 0.0, 0.0 };

				for (int c : cand)
				{
					if (tree.LeafBox(c).Dist2(posI) >= diffRadius2)
						continue;

					for (int m = tree.LeafBegin(c); m < tree.LeafEnd(c); ++m)
					{
						const Point2D Rij = posI - tree.pos[m];
						const double rij2 = Rij.length2();
						
#ifdef SIGMA_MODEL						
						double eij = 0.5 * (domRad + std::max(epsSorted[m], minEpsAst));
						double eij2 = sqr(eij);
						if (rij2 < sqr(magicConst) * eij2)
						{
							const double expr = exp(-rij2/eij2) / (PI * eij2);							
							selfI2 += (expr / eij2) * Rij;
							selfI1 += expr;
						}
#else						
						if (rij2 < diffRadius2 && rij2 > 1.e-20)
						{
							const double rij = sqrt(rij2);
							const double expr = gSorted[m] * exp(-rij * iDomRad);
							selfI2 += (expr / rij) * Rij;
							selfI1 += expr;
						}
#endif
					}
				}

				I1[i] += selfI1;
				I2[i] += selfI2;
			}
		}
	}
}//CalcDiffVeloI1I2ToWakeFromWakeFast(...)


void Velocity::CPUCalcConvVeloToSetOfPointsFromSheets(CpuTreeInfo& cntrTree, std::vector<Point2D>& velo) const
{
	const int npoints = (int)cntrTree.object.size();

	if (npoints == 0 || W.getNumberOfAirfoil() == 0)
		return;

	const int order = W.getPassport().numericalSchemes.nbodyMultipoleOrder;
	const double theta = W.getPassport().numericalSchemes.nbodyTheta;

	std::vector<Point2D> tempVelo(npoints, { 0.0, 0.0 });

	//Влияние вихревых слоев
	W.getInflTreePnlVortex().DownwardTraversalPanelsToPoints(cntrTree, tempVelo, theta, order);

#pragma omp parallel for
	for (int i = 0; i < npoints; ++i)
		velo[i] += tempVelo[i];

	tempVelo.assign(npoints, { 0.0, 0.0 });

	//Влияние присоединенного слоя источников
	if (W.isAnyMovableOrDeformable())
	{
		W.getInflTreePnlSource().DownwardTraversalPanelsToPoints(cntrTree, tempVelo, theta, order);

#pragma omp parallel for
		for (int i = 0; i < npoints; ++i)
			velo[i] += tempVelo[i];
	}
}


//KFU
//Быстрый расчет завихренности в точках расположения вихрей 
void Velocity::CalcOmegaFromWakeFast(const WakeDataBase& wakeDb, std::vector<double>& Omega)
{
	const std::vector<Vortex2D>& vtx = wakeDb.vtx;
	const int n = (int)vtx.size();
	const double minEpsAst = W.getPassport().wakeDiscretizationProperties.getMinEpsAst();

	NeighborTree tree;
	tree.Build(n, [&vtx](int i) -> const Point2D& { return vtx[i].r(); });

	std::vector<double> gSorted(n), sigma(n);
#pragma omp parallel for
	for (int k = 0; k < n; ++k)
	{
		gSorted[k] = vtx[tree.idx[k]].g();
		sigma[k] = vtx[tree.idx[k]].sigma();
		Omega[k] = 0.0;
	}

#pragma omp parallel
	{
		std::vector<int> cand;
		cand.reserve(256);

#pragma omp for schedule(dynamic, 4)
		for (int leaf = 0; leaf < tree.nLeaves; ++leaf)
		{
			/// \todo Понять природу магической константы 8.0 и синхронизировать с GPU
			double maxDiffRadius = 0.0;
			for (int k = tree.LeafBegin(leaf); k < tree.LeafEnd(leaf); ++k)
				maxDiffRadius = std::max(maxDiffRadius, 8.0 * std::max(sigma[k], minEpsAst));

			tree.CollectLeaves(tree.LeafBox(leaf), maxDiffRadius, cand);

			for (int k = tree.LeafBegin(leaf); k < tree.LeafEnd(leaf); ++k)
			{
				const int i = tree.idx[k];
				const Point2D& posI = tree.pos[k];
				const double domRad = std::max(sigma[k], minEpsAst);
				const double iDomRad = 1.0 / domRad;
				const double diffRadius2 = sqr(8.0 * domRad);

				double selfOmega = 0.0;

				for (int c : cand)
				{
					if (tree.LeafBox(c).Dist2(posI) >= diffRadius2)
						continue;

					for (int m = tree.LeafBegin(c); m < tree.LeafEnd(c); ++m)
					{
						const Point2D Rij = posI - tree.pos[m];
						const double rij2 = Rij.length2();
						if (rij2 < diffRadius2)
						{
							const double rij = sqrt(rij2);
							const double expr = gSorted[m] * exp(-rij * iDomRad);
							selfOmega += expr;
						}
					}
				}

				Omega[i] = selfOmega * IDPI * sqr(iDomRad);
			}
		}
	}
}//CalcOmegaFromWakeFast(...)

//KFU
#ifdef SIGMA_MODEL
void Velocity::CalcDeltaGammaSigmaModelFast()
{

	/// \todo Понять природу магической константы magicConst и синхронизировать с GPU
	const double magicConst = 3.0;

	const std::vector<Vortex2D>& vtx = W.getWake().vtx;
	const std::vector<double>& eps = wakeVortexesParams.epsastWake;
	const std::vector<double>& I1 = wakeVortexesParams.I1;
	const double minEps = W.getPassport().wakeDiscretizationProperties.getMinEpsAst();
	const double nu = W.getPassport().physicalProperties.nu;

	const int n = (int)vtx.size();	
	wakeVortexesParams.dGamma.assign(vtx.size(), 0.0);

	NeighborTree tree;
	tree.Build(n, [&vtx](int i) -> const Point2D& { return vtx[i].r(); });

	std::vector<double> gSorted(n);
	std::vector<double> epsSorted(n);
	std::vector<double> i1Sorted(n);

#pragma omp parallel for
	for (int k = 0; k < n; ++k)
	{
		gSorted[k] = vtx[tree.idx[k]].g();
		epsSorted[k] = eps[tree.idx[k]];
		i1Sorted[k] = I1[tree.idx[k]];
	}

#pragma omp parallel
	{
		std::vector<int> cand;
		cand.reserve(256);

		std::vector<double> dG_loc(vtx.size(), 0.0);

#pragma omp for schedule(dynamic, 4)
		for (int leaf = 0; leaf < tree.nLeaves; ++leaf)
		{
			/// \todo Понять природу магической константы magicConst и синхронизировать с GPU (см. CalcDiffVeloI1I2ToSetOfPointsFromWake)
			double maxDiffRadius = 0.0;
			for (int k = tree.LeafBegin(leaf); k < tree.LeafEnd(leaf); ++k)
				maxDiffRadius = std::max(maxDiffRadius, magicConst * std::max(eps[tree.idx[k]], minEps));

			tree.CollectLeaves(tree.LeafBox(leaf), maxDiffRadius, cand);

			for (int k = tree.LeafBegin(leaf); k < tree.LeafEnd(leaf); ++k)
			{
				const int i = tree.idx[k];
				const Point2D& posI = tree.pos[k];
				const double epsI = std::max(eps[i], minEps);
				
				const double diffRadius2 = sqr(magicConst * epsI);

				double sum = 0.0;

				for (int c : cand)
				{
					if (tree.LeafBox(c).Dist2(posI) >= diffRadius2)
						continue;

					for (int m = tree.LeafBegin(c); m < tree.LeafEnd(c); ++m)
					{
						if (m < i)
						{
							const Point2D Rij = posI - tree.pos[m];
							const double rij2 = Rij.length2();

							double eij = 0.5 * (epsI + std::max(epsSorted[m], minEps));
							double eij2 = sqr(eij);
							if (rij2 < sqr(magicConst) * eij2)
							{
								const double Wij = exp(-rij2 / eij2) / (PI * eij2);
								sum = (gSorted[m] - vtx[i].g()) * (1.0 / i1Sorted[m] + 1.0 / I1[i]) * Wij / eij2;
								dG_loc[i] += sum;
								dG_loc[tree.idx[m]] -= sum;
							}
						}
					}
				}
				//wakeVortexesParams.dGamma[i] = 2.0 * nu * sum;

			}
		}//pragma omp for leaf

#pragma omp critical
		{
			for (int j = 0; j < (int)vtx.size(); ++j)
				wakeVortexesParams.dGamma[j] += dG_loc[j]; ///////////////// ????????
		}
	}


#pragma omp parallel for
	for (int i = 0; i < (int)vtx.size(); ++i)
		wakeVortexesParams.dGamma[i] *= 2.0 * nu;
}//CalcDeltaGammaSigmaModelFast(...)
#endif


//Вычисление числителей и знаменателей диффузионных скоростей в заданном наборе точек
void Velocity::CalcDiffVeloI1I2ToSetOfPointsFromSheets(const WakeDataBase& pointsDb, const std::vector<double>& domainRadius, const Boundary& bnd, std::vector<double>& I1, std::vector<Point2D>& I2)
{
	double tCPUSTART, tCPUEND;

	tCPUSTART = omp_get_wtime();

	std::vector<double> selfI1(pointsDb.vtx.size(), 0.0);
	std::vector<Point2D> selfI2(pointsDb.vtx.size(), { 0.0, 0.0 });

#pragma warning (push)
#pragma warning (disable: 4101)
	//Локальные переменные для цикла
	Point2D Rij;
	double rij, expr;
	double diffRadius;
	double left;
	double right;
	double posJx;
	double domRad;
#pragma warning (pop)


//Оптимизированный алгоритм
//KFU
	/// \todo Сделать переменной и синхронизировать с GPU
	const int nQuadPt = 3;

	//квадратурные точки на панелях и их интенсивности вычисляются один раз
	const size_t nPnl = bnd.afl.getNumberOfPanels();
	std::vector<Point2D> quadPt(nPnl * nQuadPt);
	std::vector<double> quadG(nPnl * nQuadPt);
	NbBox quadBox;
	quadBox.SetEmpty();
	for (size_t j = 0; j < nPnl; ++j)
	{
		/// \todo Учитываем пока только нулевой момент решения
		const double ptG = bnd.sheets.freeVortexSheet(j, 0) * bnd.afl.len[j] / nQuadPt;
		for (int q = 0; q < nQuadPt; ++q)
		{
			quadPt[j * nQuadPt + q] = bnd.afl.getR(j) + bnd.afl.tau[j] * (q + 0.5) * bnd.afl.len[j] * (1.0 / nQuadPt);
			quadG[j * nQuadPt + q] = ptG;
			quadBox.Add(quadPt[j * nQuadPt + q]);
		}
	}

#pragma omp parallel for default(none) shared(selfI1, selfI2, domainRadius, pointsDb, quadPt, quadG, quadBox) private(Rij, rij, expr, domRad, diffRadius, left, right, posJx)
	for (int i = 0; i < pointsDb.vtx.size(); ++i)
	{
		const Vortex2D& vtxI = pointsDb.vtx[i];

		domRad = std::max(domainRadius[i], W.getPassport().wakeDiscretizationProperties.getMinEpsAst());

		/// \todo Понять природу магической константы 8.0 и синхронизировать с GPU
		diffRadius = 8.0 * domRad;

		//точки, удаленные от всех квадратурных точек более чем на diffRadius, вклада не получают
		if (quadBox.Dist2(vtxI.r()) >= diffRadius * diffRadius)
			continue;

		left = vtxI.r()[0] - diffRadius;
		right = vtxI.r()[0] + diffRadius;

		for (size_t jq = 0; jq < quadPt.size(); ++jq)
		{
			const Point2D& ptJ = quadPt[jq];
			posJx = ptJ[0];

			if ((left < posJx) && (posJx < right))
			{
				Rij = vtxI.r() - ptJ;
				rij = Rij.length();
				if (rij < diffRadius && rij > 1.e-10)
				{
					expr = exp(-rij / domRad);
					selfI2[i] += (quadG[jq] * expr / rij) * Rij;
					selfI1[i] += quadG[jq] * expr;
				}
			}//if (rij>1e-6)
		}//for jq
	} // for r



// Старый "лобовой" алгоритм
/* 
#pragma omp parallel for default(none) shared(selfI1, selfI2, domainRadius, bnd, pointsDb, std::cout) private(Rij, rij, expr, domRad, diffRadius, left, right, posJx)
	for (int i = 0; i < pointsDb.vtx.size(); ++i)
	{
		const Vortex2D& vtxI = pointsDb.vtx[i];

		domRad = std::max(domainRadius[i], W.getPassport().wakeDiscretizationProperties.getMinEpsAst());

		/// \todo Понять природу магической константы 8.0 и синхронизировать с GPU
		diffRadius = 8.0 * domRad;

		left = vtxI.r()[0] - diffRadius;
		right = vtxI.r()[0] + diffRadius;

		for (size_t j = 0; j < bnd.afl.getNumberOfPanels(); ++j)
		{
			/// \todo Сделать переменной и синхронизировать с GPU
			const int nQuadPt = 3;

			/// \todo Учитываем пока только нулевой момент решения
			const double ptG = bnd.sheets.freeVortexSheet(j, 0) * bnd.afl.len[j] / nQuadPt;

			for (int q = 0; q < nQuadPt; ++q)
			{
				const Point2D& ptJ = bnd.afl.getR(j) + bnd.afl.tau[j] * (q + 0.5) * bnd.afl.len[j] * (1.0 / nQuadPt);  // vorticesDb.vtx[j];
				posJx = ptJ[0];

				if ((left < posJx) && (posJx < right))
				{
					Rij = vtxI.r() - ptJ;
					rij = Rij.length();
					if (rij < diffRadius && rij > 1.e-10)
					{
						expr = exp(-rij / domRad);
						selfI2[i] += (ptG * expr / rij) * Rij;
						selfI1[i] += ptG * expr;
					}
				}//if (rij>1e-6)
			}
		}//for j
	} // for r
*/



	for (size_t i = 0; i < I1.size(); ++i)
	{
		I1[i] += selfI1[i];
		I2[i] += selfI2[i];
	}

	tCPUEND = omp_get_wtime();
	//W.getInfo('t') << "DIFF_CPU: " << tCPUEND - tCPUSTART << std::endl;
}//CalcDiffVeloI1I2ToSetOfPointsFromSheets(...)



#if defined (USE_CUDA)
//Вычисление числителей и знаменателей диффузионных скоростей в заданном наборе точек
void Velocity::GPUCalcDiffVeloI1I2ToSetOfPointsFromWake(const WakeDataBase& pointsDb, const std::vector<double>& domainRadius, const WakeDataBase& vorticesDb, std::vector<double>& I1, std::vector<Point2D>& I2)
{
	if ( (&pointsDb == &W.getWake()) || (&pointsDb == &W.getBoundary(0).virtualWake) )
	{
		size_t npt = pointsDb.vtx.size();

		if ((W.getNumberOfBoundary() > 0) && (&pointsDb == &W.getBoundary(0).virtualWake))
		{
			for (size_t q = 1; q < W.getNumberOfBoundary(); ++q)
				npt += W.getBoundary(q).virtualWake.vtx.size();
		}

		double*& dev_ptr_pt = pointsDb.devVtxPtr;
		double*& dev_ptr_dr = pointsDb.devRadPtr;

		const size_t nvt = vorticesDb.vtx.size();
		double*& dev_ptr_vt = vorticesDb.devVtxPtr;

		std::vector<Point2D> newI2(npt); // I2.size());
		std::vector<double> newI1(npt); // I1.size());
				
		double*& dev_ptr_i1 = pointsDb.devI1Ptr;
		double*& dev_ptr_i2 = pointsDb.devI2Ptr;
		double minRad = W.getPassport().wakeDiscretizationProperties.getMinEpsAst();

		if ((nvt > 0) && (npt > 0))
		{
			cuCalculateDiffVeloWake(npt, dev_ptr_pt, nvt, dev_ptr_vt, dev_ptr_i1, dev_ptr_i2, dev_ptr_dr, minRad);

			W.getCuda().CopyMemFromDev<double, 2>(npt, dev_ptr_i2, (double*)newI2.data(), 10);
			W.getCuda().CopyMemFromDev<double, 1>(npt, dev_ptr_i1, newI1.data(), 11);

			if (&pointsDb == &W.getWake())
			{
				for (size_t q = 0; q < I2.size(); ++q)
				{
					I1[q] += newI1[q];
					I2[q] += newI2[q];
				}
			}

			if ((W.getNumberOfBoundary() > 0) && (&pointsDb == &W.getBoundary(0).virtualWake))
			{
				size_t curGlobPnl = 0;

				for (size_t s = 0; s < W.getNumberOfAirfoil(); ++s) //W.getNumberOfAirfoil()
				{
					size_t nv = W.getBoundary(s).virtualWake.vtx.size();
					for (size_t q = 0; q < nv; ++q)
					{
						W.getNonConstVelocity().virtualVortexesParams[s].I1[q] += newI1[curGlobPnl + q];
						W.getNonConstVelocity().virtualVortexesParams[s].I2[q] += newI2[curGlobPnl + q];
					}
					curGlobPnl += nv;
				}
			}
		}	
	}	
}//GPUCalcDiffVeloI1I2ToSetOfPointsFromWake(...)



void Velocity::GPUCalcDiffVeloI1I2ToSetOfPointsFromWakeNBRfloat(const WakeDataBase& pointsDb, const std::vector<double>& domainRadius, const WakeDataBase& vorticesDb, std::vector<double>& I1, std::vector<Point2D>& I2, int* start, int* count, int *idx)
{
	if ((&pointsDb == &W.getWake()) || (&pointsDb == &W.getBoundary(0).virtualWake))
	{
		size_t npt = pointsDb.vtx.size();

		if ((W.getNumberOfBoundary() > 0) && (&pointsDb == &W.getBoundary(0).virtualWake))
		{
			for (size_t q = 1; q < W.getNumberOfBoundary(); ++q)
				npt += W.getBoundary(q).virtualWake.vtx.size();
		}

		double*& dev_ptr_pt = pointsDb.devVtxPtr;
		double*& dev_ptr_dr = pointsDb.devRadPtr;

		const size_t nvt = vorticesDb.vtx.size();
		double*& dev_ptr_vt = vorticesDb.devVtxPtr;

		std::vector<Point2Df> newI2f(npt); // I2.size());
		std::vector<float> newI1f(npt); // I1.size());

		float*& dev_ptr_i1f = pointsDb.devI1fPtr;
		float*& dev_ptr_i2f = pointsDb.devI2fPtr;

		double minRad = W.getPassport().wakeDiscretizationProperties.getMinEpsAst();

		if ((nvt > 0) && (npt > 0))
		{
			cuCalculateDiffVeloWakeNBR(npt, dev_ptr_pt, nvt, dev_ptr_vt, dev_ptr_i1f, dev_ptr_i2f, dev_ptr_dr, minRad, start, count, idx);

			W.getCuda().CopyMemFromDev<float, 2>(npt, dev_ptr_i2f, (float*)newI2f.data(), 10);
			W.getCuda().CopyMemFromDev<float, 1>(npt, dev_ptr_i1f, newI1f.data(), 11);

			if (&pointsDb == &W.getWake())
			{
				for (size_t q = 0; q < I2.size(); ++q)
				{
					I1[q] += newI1f[q];
					I2[q] += newI2f[q];
				}
			}

			if ((W.getNumberOfBoundary() > 0) && (&pointsDb == &W.getBoundary(0).virtualWake))
			{
				size_t curGlobPnl = 0;

				for (size_t s = 0; s < W.getNumberOfAirfoil(); ++s) //W.getNumberOfAirfoil()
				{
					size_t nv = W.getBoundary(s).virtualWake.vtx.size();
					for (size_t q = 0; q < nv; ++q)
					{
						W.getNonConstVelocity().virtualVortexesParams[s].I1[q] += newI1f[curGlobPnl + q];
						W.getNonConstVelocity().virtualVortexesParams[s].I2[q] += newI2f[curGlobPnl + q];
					}
					curGlobPnl += nv;
				}
			}
		}
	}
}//GPUCalcDiffVeloI1I2ToSetOfPointsFromWakeNBR(...)

void Velocity::GPUCalcDiffVeloI1I2ToSetOfPointsFromWakeNBRfloatJustRead(const WakeDataBase& pointsDb, const std::vector<double>& domainRadius, const WakeDataBase& vorticesDb, std::vector<double>& I1, std::vector<Point2D>& I2, float* i1, float2* i2)
{
	if ((&pointsDb == &W.getWake()) || (&pointsDb == &W.getBoundary(0).virtualWake))
	{
		size_t npt = pointsDb.vtx.size();

		if ((W.getNumberOfBoundary() > 0) && (&pointsDb == &W.getBoundary(0).virtualWake))
		{
			for (size_t q = 1; q < W.getNumberOfBoundary(); ++q)
				npt += W.getBoundary(q).virtualWake.vtx.size();
		}

		double*& dev_ptr_pt = pointsDb.devVtxPtr;
		double*& dev_ptr_dr = pointsDb.devRadPtr;

		const size_t nvt = vorticesDb.vtx.size();
		double*& dev_ptr_vt = vorticesDb.devVtxPtr;

		std::vector<Point2Df> newI2f(npt); // I2.size());
		std::vector<float> newI1f(npt); // I1.size());

		float*& dev_ptr_i1f = pointsDb.devI1fPtr;
		float*& dev_ptr_i2f = pointsDb.devI2fPtr;

		double minRad = W.getPassport().wakeDiscretizationProperties.getMinEpsAst();

		if ((nvt > 0) && (npt > 0))
		{
			//cuCalculateDiffVeloWakeNBR(npt, dev_ptr_pt, nvt, dev_ptr_vt, dev_ptr_i1f, dev_ptr_i2f, dev_ptr_dr, minRad, start, count, idx);

			cudaMemcpy(dev_ptr_i1f, i1, npt * sizeof(float), cudaMemcpyDeviceToDevice);
			cudaMemcpy(dev_ptr_i2f, i2, npt * sizeof(float2), cudaMemcpyDeviceToDevice);

			W.getCuda().CopyMemFromDev<float, 2>(npt, dev_ptr_i2f, (float*)newI2f.data(), 10);
			W.getCuda().CopyMemFromDev<float, 1>(npt, dev_ptr_i1f, newI1f.data(), 11);

			if (&pointsDb == &W.getWake())
			{
				for (size_t q = 0; q < I2.size(); ++q)
				{
					I1[q] += newI1f[q];
					I2[q] += newI2f[q];
				}
			}

			if ((W.getNumberOfBoundary() > 0) && (&pointsDb == &W.getBoundary(0).virtualWake))
			{
				size_t curGlobPnl = 0;

				for (size_t s = 0; s < W.getNumberOfAirfoil(); ++s) //W.getNumberOfAirfoil()
				{
					size_t nv = W.getBoundary(s).virtualWake.vtx.size();
					for (size_t q = 0; q < nv; ++q)
					{
						W.getNonConstVelocity().virtualVortexesParams[s].I1[q] += newI1f[curGlobPnl + q];
						W.getNonConstVelocity().virtualVortexesParams[s].I2[q] += newI2f[curGlobPnl + q];
					}
					curGlobPnl += nv;
				}
			}
		}
	}
}//GPUCalcDiffVeloI1I2ToSetOfPointsFromWakeNBR(...)





//Вычисление числителей и знаменателей диффузионных скоростей в заданном наборе точек
void Velocity::GPUCalcDiffVeloI1I2ToSetOfPointsFromSheets(const WakeDataBase& pointsDb, const std::vector<double>& domainRadius, const Boundary& bou, std::vector<double>& I1, std::vector<Point2D>& I2)
{
	if ((&pointsDb == &W.getWake()) || (&pointsDb == &W.getBoundary(0).virtualWake))
	{	
		if (bou.afl.numberInPassport == 0)
		{
			size_t npt = pointsDb.vtx.size();
			double*& dev_ptr_pt = pointsDb.devVtxPtr;
			double*& dev_ptr_dr = pointsDb.devRadPtr;

			if ((W.getNumberOfBoundary() > 0) && (&pointsDb == &W.getBoundary(0).virtualWake))
			{
				for (size_t q = 1; q < W.getNumberOfBoundary(); ++q)
					npt += W.getBoundary(q).virtualWake.vtx.size();
			}

			size_t npnl = bou.afl.getNumberOfPanels(); //vorticesDb.vtx.size();
			double*& dev_ptr_r = bou.afl.devRPtr;
			double*& dev_ptr_freeVortexSheet = bou.afl.devFreeVortexSheetPtr;
			double*& dev_ptr_freeVortexSheetLin = bou.afl.devFreeVortexSheetLinPtr;

			for (size_t q = 1; q < W.getNumberOfBoundary(); ++q)
				npnl += W.getBoundary(q).afl.getNumberOfPanels();

			std::vector<Point2D> newI2(npt);
			std::vector<double> newI1(npt);

			double*& dev_ptr_i1 = pointsDb.devI1Ptr;
			double*& dev_ptr_i2 = pointsDb.devI2Ptr;
			double minRad = W.getPassport().wakeDiscretizationProperties.getMinEpsAst();

			if ((npnl > 0) && (npt > 0))
			{
				cuCalculateDiffVeloWakeFromPanels(npt, dev_ptr_pt, npnl, dev_ptr_r, dev_ptr_freeVortexSheet, dev_ptr_freeVortexSheetLin, dev_ptr_i1, dev_ptr_i2, dev_ptr_dr, minRad);

				W.getCuda().CopyMemFromDev<double, 2>(npt, dev_ptr_i2, (double*)newI2.data(), 12);
				W.getCuda().CopyMemFromDev<double, 1>(npt, dev_ptr_i1, newI1.data(), 13);
								
				if (&pointsDb == &W.getWake())
				{
					for (size_t q = 0; q < I2.size(); ++q)
					{
						I1[q] += newI1[q];
						I2[q] += newI2[q];
					}
				}

				if ((W.getNumberOfBoundary() > 0) && (&pointsDb == &W.getBoundary(0).virtualWake))
				{
					size_t curGlobPnl = 0;

					for (size_t s = 0; s < W.getNumberOfAirfoil(); ++s) //W.getNumberOfAirfoil()
					{
						size_t nv = W.getBoundary(s).virtualWake.vtx.size();
						for (size_t q = 0; q < nv; ++q)
						{
							W.getNonConstVelocity().virtualVortexesParams[s].I1[q] += newI1[curGlobPnl + q];
							W.getNonConstVelocity().virtualVortexesParams[s].I2[q] += newI2[curGlobPnl + q];
						}
						curGlobPnl += nv;
					}
				}
			}
		}
	}	
}//GPUCalcDiffVeloI1I2ToSetOfPointsFromSheets(...)
#endif

#if defined(USE_CUDA)
void Velocity::GPUDiffVeloFAST(const std::vector<double>& domainRadius, std::vector<double>& I1, std::vector<Point2D>& I2)
{
	size_t nvt = W.getWake().vtx.size();

	std::vector<Point2D> newI2(nvt); 
	std::vector<double> newI1(nvt); 

	double*& dev_ptr_i1 = W.getWake().devI1Ptr;
	double*& dev_ptr_i2 = W.getWake().devI2Ptr;

	size_t* const& dev_nVortices = W.getCuda().dev_ptr_nVortices;

	if (nvt > 0)
	{
		W.getNonConstCuda().RefreshWake(4);
		auto& treeWake = *W.getCuda().inflTreeWake;
		treeWake.MemoryAllocate((int)W.getCuda().n_CUDA_wake);
		treeWake.Update((int)W.getWake().vtx.size(), W.getWake().devVtxPtr);
		treeWake.Build();
		treeWake.UpwardTraversal(W.getPassport().numericalSchemes.nbodyMultipoleOrder);

		double time = treeWake.I1I2CalculationWrapper(W.getPassport().wakeDiscretizationProperties.getMinEpsAst(), dev_ptr_i1, (Point2D*)dev_ptr_i2, W.getWake().devRadPtr);

		W.getCuda().CopyMemFromDev<double, 2>(nvt, dev_ptr_i2, (double*)newI2.data(), 10);
		W.getCuda().CopyMemFromDev<double, 1>(nvt, dev_ptr_i1, newI1.data(), 11);

		for (size_t q = 0; q < I2.size(); ++q)
		{
			I1[q] += newI1[q];
			I2[q] += newI2[q];
		}
	}
}
#endif

// Очистка старых массивов под хранение скоростей, выделение новой памяти и обнуление
void Velocity::ResizeAndZero()
{
	W.getTimers().start("ConvVel");	
	wakeVortexesParams.convVelo.clear();
	wakeVortexesParams.convVelo.resize(W.getWake().vtx.size(), { 0.0, 0.0 });
	W.getTimers().stop("ConvVel");

	W.getTimers().start("DiffVel");
	wakeVortexesParams.I0.clear();
	wakeVortexesParams.I0.resize(W.getWake().vtx.size(), 0.0);

	wakeVortexesParams.I1.clear();
	wakeVortexesParams.I1.resize(W.getWake().vtx.size(), 0.0);

	wakeVortexesParams.I2.clear();
	wakeVortexesParams.I2.resize(W.getWake().vtx.size(), { 0.0, 0.0 });

	wakeVortexesParams.I3.clear();
	wakeVortexesParams.I3.resize(W.getWake().vtx.size(), { 0.0, 0.0 });

	wakeVortexesParams.diffVelo.clear();
	wakeVortexesParams.diffVelo.resize(W.getWake().vtx.size(), { 0.0, 0.0 });

	wakeVortexesParams.epsastWake.clear();
	wakeVortexesParams.epsastWake.resize(W.getWake().vtx.size(), 0.0);
	W.getTimers().stop("DiffVel");

	//Создаем массивы под виртуальные вихри
	W.getTimers().start("ConvVel");
	virtualVortexesParams.clear();
	virtualVortexesParams.resize(W.getNumberOfBoundary());
	W.getTimers().stop("ConvVel");

	for (size_t bou = 0; bou < W.getNumberOfBoundary(); ++bou)
	{
		W.getTimers().start("ConvVel");
		virtualVortexesParams[bou].convVelo.clear();
		virtualVortexesParams[bou].convVelo.resize(W.getBoundary(bou).virtualWake.vtx.size(), { 0.0, 0.0 });
		W.getTimers().stop("ConvVel");

		W.getTimers().start("DiffVel");
		virtualVortexesParams[bou].I0.clear();
		virtualVortexesParams[bou].I0.resize(W.getBoundary(bou).virtualWake.vtx.size(), 0.0);

		virtualVortexesParams[bou].I1.clear();
		virtualVortexesParams[bou].I1.resize(W.getBoundary(bou).virtualWake.vtx.size(), 0.0);

		virtualVortexesParams[bou].I2.clear();
		virtualVortexesParams[bou].I2.resize(W.getBoundary(bou).virtualWake.vtx.size(), { 0.0, 0.0 });

		virtualVortexesParams[bou].I3.clear();
		virtualVortexesParams[bou].I3.resize(W.getBoundary(bou).virtualWake.vtx.size(), { 0.0, 0.0 });

		virtualVortexesParams[bou].diffVelo.clear();
		virtualVortexesParams[bou].diffVelo.resize(W.getBoundary(bou).virtualWake.vtx.size(), { 0.0, 0.0 });

		virtualVortexesParams[bou].epsastWake.clear();
		virtualVortexesParams[bou].epsastWake.resize(W.getBoundary(bou).virtualWake.vtx.size(), 0.0);

		W.getTimers().stop("DiffVel");
	}
}//ResizeAndZero()


void Velocity::SaveVisStress()
{
	if ((W.getPassport().timeDiscretizationProperties.saveVtxStep > 0) && (W.ifDivisible(W.getPassport().timeDiscretizationProperties.saveVisStress)))
		//		if ((W.getPassport().timeDiscretizationProperties.saveVTK > 0) && (W.ifDivisible(10)) && (W.getNumberOfAirfoil() > 0))
	{
		for (size_t q = 0; q < W.getNumberOfAirfoil(); ++q)
		{
			if (q == 0)
				VMlib::CreateUserDirectory(W.getPassport().dir, "visStress");

			std::stringstream ss;
			ss << "VisStress_" << q << "-";
			std::string fname = VMlib::fileNameStep(ss.str(), W.getPassport().timeDiscretizationProperties.nameLength, W.getCurrentStep(), "txt");
			std::ofstream outfile;
			outfile.open(W.getPassport().dir + "visStress/" + fname);

			outfile << W.getAirfoil(q).viscousStress.size() << std::endl; //Сохранение числа вихрей в пелене

			for (size_t i = 0; i < W.getAirfoil(q).viscousStress.size(); ++i)
			{
				const Point2D& r = 0.5 * (W.getAirfoil(q).getR(i + 1) + W.getAirfoil(q).getR(i));
				
				//Делим обратно на длину панели, чтобы получить размерность напряжения
				double gi = W.getAirfoil(q).viscousStress[i] / W.getAirfoil(q).len[i];
				outfile << static_cast<int>(i) << " " << r[0] << " " << r[1] << " " << gi << std::endl;
			}//for i	
			outfile.close();
		}
	}
}//SaveVisStress()



//Генерация вектора влияния вихревого следа на профиль
void Velocity::GetWakeInfluenceToRhs(const Airfoil& afl, std::vector<double>& wakeRhs) const
{
	size_t np = afl.getNumberOfPanels();
	size_t shDim = W.getBoundary(afl.numberInPassport).sheetDim;

	wakeRhs.resize(W.getBoundary(afl.numberInPassport).GetUnknownsSize());

	//локальные переменные для цикла	
	std::vector<double> velI(shDim, 0.0);

#pragma omp parallel for default(none) shared(shDim, afl, np, wakeRhs, IDPI) private(velI)
	for (int i = 0; i < np; ++i)
	{
		velI.assign(shDim, 0.0);

		if (W.getWake().vtx.size() > 0)
		{
			//Учет влияния следа
			afl.GetInfluenceFromVorticesToPanel(i, W.getWake().vtx.data(), W.getWake().vtx.size(), velI);
		}

		if (W.getSource().vtx.size() > 0)
		{
			//Учет влияния источников
			afl.GetInfluenceFromSourcesToPanel(i, W.getSource().vtx.data(), W.getSource().vtx.size(), velI);
		}

		for (size_t j = 0; j < shDim; ++j)
			velI[j] *= IDPI / afl.len[i];

		wakeRhs[i] = velI[0];

		if (shDim != 1)
			wakeRhs[np + i] = velI[1];
	}//for i
}//GetWakeInfluenceToRhs(...)

void Velocity::CPUGetFASTWakeInfluenceToRhs(std::vector<double>& wakeRhs, std::vector<double>& wakeRhsLin) const
{
	const size_t nvt = W.getWake().vtx.size();


	size_t nTotPan = 0;

	for (size_t s = 0; s < W.getNumberOfAirfoil(); ++s)
		nTotPan += W.getAirfoil(s).getNumberOfPanels();

	wakeRhs.assign(nTotPan, 0.0);
	wakeRhsLin.assign(nTotPan, 0.0);

	if (nvt > 0)
	{
		auto& inflTree = W.getInflTreeWake();

		auto& cntrTree = W.getCntrTreePnl();

		inflTree.DownwardTraversalVorticesToPanels(
			cntrTree,
			wakeRhs,
			wakeRhsLin,
			W.getPassport().numericalSchemes.nbodyTheta,
			W.getPassport().numericalSchemes.nbodyMultipoleOrder);
	}
}//CPUGetFASTWakeInfluenceToRhs(...)

#if defined(USE_CUDA)
//Генерация вектора влияния вихревого следа на профиль
void Velocity::GPUGetWakeInfluenceToRhs(const Airfoil& afl, std::vector<double>& wakeVelo) const
{
	size_t shDim = W.getBoundary(afl.numberInPassport).sheetDim;

	const size_t& nvt = W.getWake().vtx.size();
	const size_t& nsr = W.getSource().vtx.size();

	if (afl.numberInPassport == 0)
	{
		size_t nTotPan = 0;
		for (size_t s = 0; s < W.getNumberOfAirfoil(); ++s)
			nTotPan += W.getAirfoil(s).getNumberOfPanels();

		double*& dev_ptr_pt = afl.devRPtr;
		double*& dev_ptr_vt = W.getWake().devVtxPtr;
		double*& dev_ptr_sr = W.getSource().devVtxPtr;
		double*& dev_ptr_rhs = afl.devRhsPtr;
		double*& dev_ptr_rhsLin = afl.devRhsLinPtr;

		std::vector<double> locrhs(nTotPan);
		std::vector<double> locrhsLin(nTotPan);

		if ((nvt > 0) || (nsr > 0))
		{
			cuCalculateRhs(nTotPan, dev_ptr_pt, nvt, dev_ptr_vt, nsr, dev_ptr_sr, dev_ptr_rhs, dev_ptr_rhsLin);

			std::vector<double> newRhs(nTotPan), newRhsLin(nTotPan);

			W.getCuda().CopyMemFromDev<double, 1>(nTotPan, dev_ptr_rhs, newRhs.data(), 22);
			if (shDim != 1)
				W.getCuda().CopyMemFromDev<double, 1>(nTotPan, dev_ptr_rhsLin, newRhsLin.data(), 22);

			size_t curGlobPnl = 0;
			for (size_t s = 0; s < W.getNumberOfAirfoil(); ++s)
			{
				std::vector<double>& tmpRhs = W.getNonConstAirfoil(s).tmpRhs;
				const size_t& np = W.getAirfoil(s).getNumberOfPanels();
				tmpRhs.resize(0);
				tmpRhs.insert(tmpRhs.end(), newRhs.begin() + curGlobPnl, newRhs.begin() + curGlobPnl + np);
				if (shDim != 1)
					tmpRhs.insert(tmpRhs.end(), newRhsLin.begin() + curGlobPnl, newRhsLin.begin() + curGlobPnl + np);

				curGlobPnl += np;
			}
		}
	}

	if ((nvt > 0) || (nsr > 0))
		wakeVelo = std::move(afl.tmpRhs);
	else
		wakeVelo.resize(afl.getNumberOfPanels() * (W.getPassport().numericalSchemes.boundaryCondition.second), 0.0);

}//GPUGetWakeInfluenceToRhs(...)
#endif

#if defined(USE_CUDA)
//Генерация вектора влияния вихревого следа на профиль
void Velocity::GPUFASTGetWakeInfluenceToRhs(const Airfoil & afl, std::vector<double>&wakeVelo) const
{
	size_t shDim = W.getBoundary(afl.numberInPassport).sheetDim;

	const size_t& nvt = W.getWake().vtx.size();
	const size_t& nsr = W.getSource().vtx.size();

	auto& inflTree = *W.getCuda().inflTreeWake;
	const int& order = W.getPassport().numericalSchemes.nbodyMultipoleOrder;

	if (afl.numberInPassport == 0)
	{	
		size_t nTotPan = 0;
		for (size_t s = 0; s < W.getNumberOfAirfoil(); ++s)
			nTotPan += W.getAirfoil(s).getNumberOfPanels();

		double*& dev_ptr_pt = afl.devRPtr;
		double*& dev_ptr_vt = W.getWake().devVtxPtr;
		double*& dev_ptr_sr = W.getSource().devVtxPtr;
		double*& dev_ptr_rhs = afl.devRhsPtr;
		double*& dev_ptr_rhsLin = afl.devRhsLinPtr;
		std::vector<double> locrhs(nTotPan);
		std::vector<double> locrhsLin(nTotPan);

		if ((nvt > 0) || (nsr > 0))
		{
			//double timingsToRHS[7];

			double* linPtr = (double*)((shDim == 1) ? nullptr : dev_ptr_rhsLin);

			auto& inflTree = *W.getCuda().inflTreeWake;
			auto& cntrTree = *W.getCuda().cntrTreePnl;

			inflTree.DownwardTraversalVorticesToPanels(cntrTree, (double*)dev_ptr_rhs, 
				linPtr, W.getPassport().numericalSchemes.nbodyTheta, W.getPassport().numericalSchemes.nbodyMultipoleOrder);
			
			std::vector<double> newRhs(nTotPan), newRhsLin(nTotPan);

			W.getCuda().CopyMemFromDev<double, 1>(nTotPan, dev_ptr_rhs, newRhs.data(), 22);
			if (shDim != 1)
				W.getCuda().CopyMemFromDev<double, 1>(nTotPan, dev_ptr_rhsLin, newRhsLin.data(), 22);

			size_t curGlobPnl = 0;
			for (size_t s = 0; s < W.getNumberOfAirfoil(); ++s)
			{
				std::vector<double>& tmpRhs = W.getNonConstAirfoil(s).tmpRhs;
				const size_t& np = W.getAirfoil(s).getNumberOfPanels();
				tmpRhs.resize(0);
				tmpRhs.insert(tmpRhs.end(), newRhs.begin() + curGlobPnl, newRhs.begin() + curGlobPnl + np);
				if (shDim != 1)
					tmpRhs.insert(tmpRhs.end(), newRhsLin.begin() + curGlobPnl, newRhsLin.begin() + curGlobPnl + np);

				curGlobPnl += np;
			}
		}
	}

	if ((nvt > 0) || (nsr > 0))
		wakeVelo = std::move(afl.tmpRhs);
	else
		wakeVelo.resize(afl.getNumberOfPanels() * (W.getPassport().numericalSchemes.boundaryCondition.second), 0.0);
}//GPUGetWakeInfluenceToRhsFAST(...)
#endif



void Velocity::FillRhs(Eigen::VectorXd& rhsReord) const
{
	Eigen::VectorXd locRhs;
	std::vector<double> lastRhs(W.getNumberOfBoundary());

	size_t currentRow = 0;
	size_t currentSkosRow = 0;

	size_t nAllVars = 0;
	for (size_t bou = 0; bou < W.getNumberOfBoundary(); ++bou)
		nAllVars += W.getBoundary(bou).GetUnknownsSize();

	//Временные массивы для хранения правой части по быстрому методу (размеры задаются внутри CPUGetFASTWakeInfluenceToRhs)
	std::vector<double> fastWakeRhs;
	std::vector<double> fastWakeRhsLin;

#ifndef USE_CUDA
	if (W.getPassport().numericalSchemes.velocityComputation.second == 1) //Быстрый метод на CPU
		CPUGetFASTWakeInfluenceToRhs(fastWakeRhs, fastWakeRhsLin);
#endif

	size_t curGlobPnl = 0;
	
	W.timerRhs.reset();

	for (size_t bou = 0; bou < W.getNumberOfBoundary(); ++bou)
	{
		const Airfoil& afl = W.getAirfoil(bou);
		size_t np = afl.getNumberOfPanels();

		size_t nVars;

		nVars = W.getBoundary(bou).GetUnknownsSize();
		locRhs.resize(nVars);

		std::vector<double> wakeRhs;

		double tt1 = omp_get_wtime();

#if (defined(__CUDACC__) || defined(USE_CUDA)) && (defined(CU_RHS))		
		W.timerRhs.start();
		if (W.getPassport().numericalSchemes.velocityComputation.second == 1)		
			GPUFASTGetWakeInfluenceToRhs(afl, wakeRhs);
		else
			GPUGetWakeInfluenceToRhs(afl, wakeRhs);
		W.timerRhs.stop();
#else
		if (W.getPassport().numericalSchemes.velocityComputation.second == 1) //Собираем результат из быстрого метода
		{
			size_t shDim = W.getBoundary(afl.numberInPassport).sheetDim;

			wakeRhs.assign(np * shDim, 0.0);

			for (size_t i = 0; i < np; ++i)
			{
				wakeRhs[i] = fastWakeRhs[curGlobPnl + i];

				if (shDim != 1)
					wakeRhs[np + i] = fastWakeRhsLin[curGlobPnl + i];
			}
			curGlobPnl += np;
		}
		else
			GetWakeInfluenceToRhs(afl, wakeRhs); //Прямой расчет

		//std::string vname = VMlib::fileNameStep("rhsLinBH", 0, wakeRhs.size(), "txt");
		//std::ofstream velofile;
		//velofile.open(W.getPassport().dir + vname);

		//for (int i = 0; i < wakeRhs.size(); ++i)
		//	velofile << wakeRhs[i] << "\n";
		//velofile.close();
		//exit(-124);
#endif	

		std::vector<double> vInfRhs;
		afl.GetInfluenceFromVInfToPanel(vInfRhs);

#pragma omp parallel for \
	default(none) \
	shared(locRhs, afl, bou, wakeRhs, vInfRhs, np) \
	schedule(dynamic, DYN_SCHEDULE)
		for (int i = 0; i < (int)afl.getNumberOfPanels(); ++i)
		{
			locRhs(i) = -vInfRhs[i] - wakeRhs[i] + 0.25 * ((afl.getV(i) + afl.getV(i + 1)) & afl.tau[i]); //0.25 * (afl.getV(i) + afl.getV(i + 1))*afl.tau[i] - прямолинейные
			if (W.getBoundary(bou).sheetDim > 1)
				locRhs(np + i) = -vInfRhs[np + i] - wakeRhs[np + i];

			//!!!!!!!!!!!влияние присоединенных слоев от самого себя и от других профилей				
			//Если включен быстрый метод и есть подвижные тела, то пока что все равно вычисляем IQ
			if (W.isAnyMovableOrDeformable())
			{
				for (size_t q = 0; q < W.getNumberOfBoundary(); ++q)
				{
					const auto& sht = W.getBoundary(q).sheets;
					const auto& iq = W.getIQ(bou, q);

					const Airfoil& aflOther = W.getAirfoil(q);
					if (W.getMechanics(q).isMoves)
					{
						for (size_t j = 0; j < aflOther.getNumberOfPanels(); ++j)
						{
							if ((i != j) || (bou != q))
							{
								locRhs(i) += -iq.first(i, j) * sht.attachedVortexSheet(j, 0);
								locRhs(i) += -iq.second(i, j) * sht.attachedSourceSheet(j, 0);
							}//if (i != j)

						}//for j
					}
				}//for q
			}
		}//for i

		lastRhs[bou] = 0.0;

//#pragma omp parallel for //НЕЛЬЗЯ!!!
		for (int q = 0; q < (int)afl.gammaThrough.size(); ++q)
			lastRhs[bou] += afl.gammaThrough[q];

		////////////////////////////////////////////////////////////////

		const double currT = W.getCurrentTime();
		const double dt = W.getPassport().timeDiscretizationProperties.dt;

		lastRhs[bou] += (W.getMechanics(bou).circulation - W.getMechanics(bou).circulationOld) * (W.getAirfoil(bou).inverse ? 1.0 : -1.0);

		////////////////////////////////////////////////////////////////

		//размазываем правую часть		
		for (size_t i = 0; i < nVars; ++i)
			rhsReord(i + currentSkosRow) = locRhs(i);

		rhsReord(nAllVars + bou) = lastRhs[bou];

		currentRow += nVars + 1;
		currentSkosRow += nVars;
	}// for bou


	////////////////////////// ТЕСТИРУЕМ ПРОИЗВОДИТЕЛЬНОСТЬ //////////////////////////////////
	/*
	std::ofstream treeTimeFile;
	if (W.getCurrentStep() == 0)
	{
		treeTimeFile.open(W.getPassport().dir + "/dbg/rhsTime.csv");
		treeTimeFile << "step,time,Nvtx,Npnl,tDNW,tDNWgpu\n";
	}
	else
		treeTimeFile.open(W.getPassport().dir + "/dbg/rhsTime.csv", std::ios::app);


	treeTimeFile << W.getCurrentStep() << ',' << W.getCurrentTime() << ',' << W.getInflTreeWake().object.size() << ',' << W.getCntrTreePnl().object.size() << ',' \
				<< timerRhsTest.duration() << ',' << W.timerRhs.duration() << '\n';

	treeTimeFile.close();
	//*/
}




//Вычисление конвективных скоростей вихрей и виртуальных вихрей в вихревом следе, а также в точках wakeVP
void Velocity::CalcConvVelo()
{
	//VMlib::vmTimer Tmr1("a"), Tmr2("b"), Tmr3("c"), Tmr4("d"), Tmr5("e"), Tmr6("f");
	
	W.getTimers().start("ConvVel");
	
	//Влияние следа на след
#if (defined(__CUDACC__) || defined(USE_CUDA)) && (defined(CU_CONV_TOWAKE))		
	//Вызов виртуальной функции

	W.timerConvVelo.reset();
	W.timerConvVelo.start();

	VMlib::vmTimer timerAgpu, timerBgpu;

	//Tmr1.start();
	std::unique_ptr<BHcu::CudaTreeInfo>& cntrTree = W.getNonConstCuda().cntrTreeWake;
	auto& treeWake = *W.getNonConstCuda().inflTreeWake;
	if (W.getPassport().numericalSchemes.velocityComputation.second == 1)
	{
		cntrTree->MemoryAllocate((int)W.getCuda().n_CUDA_wake);
		cntrTree->Update((int)W.getWake().vtx.size(), W.getWake().devVtxPtr);
		cntrTree->Build();

		//Перестроение дерева для вихрей //todo //временно для корректного расчета epsast
		treeWake.MemoryAllocate((int)W.getCuda().n_CUDA_wake);
		treeWake.Update((int)W.getWake().vtx.size(), W.getWake().devVtxPtr);
		timerAgpu.start();		
		treeWake.Build();
		timerAgpu.stop();

		timerBgpu.start();
		treeWake.UpwardTraversal(W.getPassport().numericalSchemes.nbodyMultipoleOrder);
		timerBgpu.stop();
	}
	//Tmr1.stop();

	//Tmr2.start();
	double timerCgpuduration = GPUCalcConvVeloToSetOfPointsFromWake(W.getNonConstCuda().cntrTreeWake, W.getWake(), wakeVortexesParams.convVelo, wakeVortexesParams.epsastWake, true, true);
	//Tmr2.stop();

	W.timerConvVelo.stop();

	/// FMM ///
	/*
	std::vector<fmm::particle2d> sources(W.getWake().vtx.size());
	#pragma omp parallel for
	for (int i = 0; i < (int)sources.size(); ++i)
	{
		const auto& w = W.getWake().vtx[i];
	
		sources[i].center = fmm::point2d(w.r()[0], w.r()[1]);
		sources[i].q = w.g();
		sources[i].morton_code = 0;
	}
	
	auto targets = sources;
	for (int i = 0; i < (int)sources.size(); ++i)
		targets[i].q = 0;

	double t = omp_get_wtime();
	//fmm::ComputeExact<fmm::InteractionType::Potential2d>(sources, targets); // or fmm::gpu::ComputeExact... for gpu version
	fmm::ComputeExact<fmm::InteractionType::Force2d>(sources, targets); // or fmm::gpu::ComputeExact... for gpu version
	std::cout << "Compute exact time = " << omp_get_wtime() - t << std::endl;
	
	t = omp_get_wtime();	

	fmm::FastMultipole fmm(sources, targets, 1.e-8, fmm::FMM_AUTO, fmm::FMM_AUTO); // or fmm::gpu::FastMultipole... for gpu version
	fmm::ReadError<fmm::InteractionType::Force2d>(fmm.forces);
	//fmm::ReadError<fmm::InteractionType::Potential2d>(fmm.potentials);	
	std::cout << "Total time = " << omp_get_wtime() - t << std::endl;
	*/
	


	////////////////////////// ТЕСТИРУЕМ ПРОИЗВОДИТЕЛЬНОСТЬ //////////////////////////////////
	/*
	std::ofstream treeTimeFile;
	if (W.getCurrentStep() == 0)
	{
		treeTimeFile.open(W.getPassport().dir + "/dbg/treeTime.csv");
		treeTimeFile << "step,time,N,lev,averPoints,tBUI,tUPW,tDNW,tBUIgpu,tUPWgpu,tDNWgpu\n";
	}
	else
		treeTimeFile.open(W.getPassport().dir + "/dbg/treeTime.csv", std::ios::app);


	int estLevel = std::max(4, (int)(log2(W.getWake().vtx.size())));

	for (int controlLevel = std::max(estLevel - 2, 1); controlLevel <= estLevel + 2; ++controlLevel)
	{
		VMlib::vmTimer timerA, timerB;
		if (W.getWake().vtx.size() > 0)
		{
			if (W.getPassport().numericalSchemes.velocityComputation.second == 1)
			{
				W.getInflTreeWake().Update(W.getWake().vtx, controlLevel);
				timerA.start();
				W.getInflTreeWake().Build();
				timerA.stop();
				timerB.start();
				W.getInflTreeWake().UpwardTraversal(W.getPassport().numericalSchemes.nbodyMultipoleOrder);
				timerB.stop();

				W.getCntrTreeWake().Update(W.getWake().vtx, controlLevel);
				W.getCntrTreeWake().Build();
				W.getCntrTreeWake().UpwardTraversal(W.getPassport().numericalSchemes.nbodyMultipoleOrder);
			}

			std::vector<Point2D> tempVelo(wakeVortexesParams.convVelo.size());
			std::vector<double> tempRadius(wakeVortexesParams.epsastWake.size());

			//Вызов виртуальной функции				
			double timerCduration = CalcConvVeloToSetOfPointsFromWake(W.getWake(), tempVelo, tempRadius, true, false);

			int nObjInContr = 0;
			for (int c = 0; c < W.getCntrTreeWake().indexControlCells.size(); ++c)
			{
				const auto& idx = W.getCntrTreeWake().indexControlCells[c];
				if (idx > W.getCntrTreeWake().object.size())
					nObjInContr += 1;
				else
				{
					nObjInContr += W.getCntrTreeWake().range[idx].second - W.getCntrTreeWake().range[idx].first + 1;
				}
			}
			
			treeTimeFile << W.getCurrentStep() << ',' << W.getCurrentTime() << ',' << W.getInflTreeWake().object.size() << ',' \
				<< controlLevel << ',' << (double)nObjInContr / W.getCntrTreeWake().indexControlCells.size() << ',' \
				<< timerA.duration() << ',' << timerB.duration() << ',' << timerCduration << ',' \
				<< timerAgpu.duration() << ',' << timerBgpu.duration() << ',' << timerCgpuduration << '\n';
		}
	}
	treeTimeFile.close();
	//*/
#else

	W.timerConvVelo.reset();
	W.timerConvVelo.start();
	if (W.getWake().vtx.size() > 0)
	{
		if (W.getPassport().numericalSchemes.velocityComputation.second == 1)
		{
			
			//KFU			
			//более глубокий уровень контрольных ячеек заметно ускоряет обход дерева на CPU при той же точности
			int estOptLevel = std::max(4, (int)(log2(W.getWake().vtx.size())));
			//контрольные ячейки по числу вихрей (не более 128), а не по уровню: иначе по мере удлинения следа
			//ячейки в плотной области у тела укрупняются и обход дерева сильно замедляется
			W.getInflTreeWake().controlCellSize = 128;

			//Tmr1.start();
			W.getInflTreeWake().Update(W.getWake().vtx, estOptLevel);
			W.getInflTreeWake().Build();
			W.getInflTreeWake().UpwardTraversal(W.getPassport().numericalSchemes.nbodyMultipoleOrder);
			//Tmr1.stop();
		}
		
		//Вызов виртуальной функции	
		//Tmr2.start();
		CalcConvVeloToSetOfPointsFromWake(W.getWake(), wakeVortexesParams.convVelo, wakeVortexesParams.epsastWake, true, true);
		
		/*
		int cntSmallEpsAst = 0;

		for (size_t i = 0; i < wakeVortexesParams.epsastWake.size(); ++i)
			if (wakeVortexesParams.epsastWake[i] < 1.e-7)
			{
				wakeVortexesParams.epsastWake[i] = 0.1 * W.getPassport().wakeDiscretizationProperties.epscol;
				++cntSmallEpsAst;
			}
		if (cntSmallEpsAst)
			W.getInfo('t') << "cntSmallEpsAst = " << cntSmallEpsAst << "\n";
		*/

		//Tmr2.stop();

		//std::string vname = VMlib::fileNameStep("VeloBH", 0, wakeVortexesParams.convVelo.size(), "txt");
		//std::ofstream velofile;
		//velofile.open(W.getPassport().dir + vname);

		//for (int i = 0; i < wakeVortexesParams.convVelo.size(); ++i)
		//	velofile << wakeVortexesParams.convVelo[i][0] << " " << wakeVortexesParams.convVelo[i][1] << "\n";
		//velofile.close();
	}
	W.timerConvVelo.stop();
	
	
	/// FMM ///
	/*
	VMlib::vmTimer timerExact;

	if (W.getWake().vtx.size() > 0)
	{
		std::vector<fmm::particle2d> sources(W.getWake().vtx.size());
		#pragma omp parallel for
		for (int i = 0; i < (int)sources.size(); ++i)
		{
			const auto& w = W.getWake().vtx[i];

			sources[i].center = fmm::point2d(w.r()[0], w.r()[1]);
			sources[i].q = w.g();
			sources[i].morton_code = 0;
		}

		auto targets = sources;
		for (int i = 0; i < (int)sources.size(); ++i)
			targets[i].q = 0;

		//double t = omp_get_wtime();
		//fmm::ComputeExact<fmm::InteractionType::Potential2d>(sources, targets); // or fmm::gpu::ComputeExact... for gpu version
		timerExact.start();
		fmm::ComputeExact<fmm::InteractionType::Force2d>(sources, targets); // or fmm::gpu::ComputeExact... for gpu version
		timerExact.stop();
		//std::cout << "Compute exact time = " << omp_get_wtime() - t << std::endl;

		//t = omp_get_wtime();

		fmm::FastMultipole fmm(sources, targets, 1.e-8, fmm::FMM_AUTO, fmm::FMM_AUTO); // or fmm::gpu::FastMultipole... for gpu version
		fmm::ReadError<fmm::InteractionType::Force2d>(fmm.forces);
		//fmm::ReadError<fmm::InteractionType::Potential2d>(fmm.potentials);
		//std::cout << "Total time = " << omp_get_wtime() - t << std::endl;

		std::cout << "Hybrid time ConvVelo Wake = " << fullTimer.duration() <<
			//W.timerConvVelo.duration() << 
			" ( " << timeUpd1 + timeUpd2 + timeBld1 + timeBld2 + timeUpw1 + timeUpw2 + timeDnw << " )" << '\n';

		fmm::ReadErrorHyb(*((std::vector<std::array<double, 2>>*) &wakeVortexesParams.convVelo));
		std::cout << "Exact time = " << timerExact.duration() << '\n';
	}
	//*/



#endif

	//Tmr3.start();

	std::vector<Point2D> nullVector(0);
	//вычисление конвективных скоростей по закону Био-Савара от виртуальных вихрей (точнее, от слоев)
	for (size_t bou = 0; bou < W.getNumberOfBoundary(); ++bou)
	{
		//Влияние на след от панелей
#if (defined(__CUDACC__) || defined(USE_CUDA)) && (defined(CU_CONVVIRT))	

		switch (W.getPassport().numericalSchemes.velocityComputation.second)
		{
		case 0:
			W.getBoundary(bou).GPUCalcConvVelocityToSetOfPointsFromSheets(W.getWake(), wakeVortexesParams.convVelo);
			break;
		case 1:
			if (bou == 0)
				GPUCalcConvVelocityToSetOfPointsFromSheets(W.getNonConstCuda().cntrTreeWake, W.getWake(), wakeVortexesParams.convVelo);
			break;
		}
		//		

#else
		switch (W.getPassport().numericalSchemes.velocityComputation.second)
		{
		case 0:
			W.getBoundary(bou).CalcConvVelocityToSetOfPointsFromSheets(W.getWake(), wakeVortexesParams.convVelo);
			break;

		case 1:
			if (bou == 0)
				CPUCalcConvVeloToSetOfPointsFromSheets(W.getInflTreeWake(), wakeVortexesParams.convVelo);
			break;
		}
#endif
	}
	//Tmr3.stop();
		
	//Скорости только что рожденных вихрей
	//Tmr4.start();
	{
		size_t nVirtVortices = 0;
		for (size_t bou = 0; bou < W.getNumberOfBoundary(); ++bou)
			nVirtVortices += W.getBoundary(bou).virtualWake.vtx.size();

		size_t counter = wakeVortexesParams.convVelo.size() - nVirtVortices;

		for (size_t bou = 0; bou < W.getNumberOfBoundary(); ++bou)
			for (size_t v = 0; v < W.getBoundary(bou).virtualWake.vtx.size(); ++v)
			{
				wakeVortexesParams.convVelo[counter] = W.getBoundary(bou).afl.getV(W.getBoundary(bou).virtualWake.aflPan[v].second) \
					+ W.getBoundary(bou).virtualWake.vecHalfGamma[v] \
					- W.getV0();
				++counter;
			}
	}
	//Tmr4.stop();

	//Заполнение структур данных виртуальных вихрей
	//Tmr5.start();
	{
		size_t nVirtVortices = 0;
		for (size_t bou = 0; bou < W.getNumberOfBoundary(); ++bou)
			nVirtVortices += W.getBoundary(bou).virtualWake.vtx.size();

		size_t counter = wakeVortexesParams.convVelo.size() - nVirtVortices;

		for (size_t bou = 0; bou < W.getNumberOfBoundary(); ++bou)
			for (size_t v = 0; v < W.getBoundary(bou).virtualWake.vtx.size(); ++v)
			{
				virtualVortexesParams[bou].convVelo[v] = wakeVortexesParams.convVelo[counter];
				virtualVortexesParams[bou].epsastWake[v] = wakeVortexesParams.epsastWake[counter];
				++counter;
			}
	}
	//Tmr5.stop();

	W.getTimers().stop("ConvVel");
	W.getTimers().start("VelPres");

	//Tmr6.start();
	//вычисление скоростей в заданных точках только на соответствующем шаге по времени
	if ((W.getPassport().timeDiscretizationProperties.saveVPstep > 0) && (!(W.getCurrentStep() % W.getPassport().timeDiscretizationProperties.saveVPstep)))
#ifdef OPTIMIZER	
		if ((W.getCurrentStep() >= OPTIMIZER_START_STEP && W.getCurrentStep() <= OPTIMIZER_STOP_STEP) || W.getCurrentStep() == 0)
			CalcVeloToWakeVP();
#else		
		CalcVeloToWakeVP();
#endif
	//Tmr6.stop();

	//////////////////////////////////////////
	/*if ((W.getPassport().timeDiscretizationProperties.saveVPstep > 0) && (!(W.getCurrentStep() % W.getPassport().timeDiscretizationProperties.saveVPstep)))
	{
		int currentStep = W.getCurrentStep();
		if (currentStep >= 1100 && currentStep <= 1300)
		{
			CalcVeloToWakeVP();
			optimizedVelocity.AddVelocities(W.getNonConstMeasureVP().getNonConstVelocity());
		}

		if (currentStep == 1200)
		{
			optimizedVelocity.PerformAveragingVelo(W.getPassport().dir);
		}
	}*/
	/////////////////////////////////////////

	//std::cout << "ConvVelo: " << Tmr1.duration() << " " << Tmr2.duration() << " " << Tmr3.duration() << " "
	//	<< Tmr4.duration() << " " << Tmr5.duration() << " " << Tmr6.duration() << "\n";

	W.getTimers().stop("VelPres");
}//CalcConvVelo()



//Вычисление конвективных скоростей вихрей в точках wakeVP
void Velocity::CalcVeloToWakeVP()
{
	//VMlib::vmTimer T1, T2, T3, T4, T5, T6;

	//T1.start();
	std::vector<Point2D> velConvWake;
	std::vector<std::vector<Point2D>> velConvBou;

	int addWSize = (int)W.getMeasureVP().getWakeVP().vtx.size();

	if (addWSize == 0)
		return;
	
	
	velConvWake.resize(addWSize, { 0.0, 0.0 });

	velConvBou.resize(W.getNumberOfBoundary());
	for (size_t i = 0; i < W.getNumberOfBoundary(); ++i)
		velConvBou[i].resize(addWSize, { 0.0, 0.0 });

	std::vector<Point2D>& velocityRef = W.getNonConstMeasureVP().getNonConstVelocity();
	velocityRef.assign(addWSize, W.getV0());

	//T1.stop();

	//T2.start();

#if (defined(USE_CUDA))
	W.getNonConstCuda().RefreshVP();
#endif	
	//T2.stop();

#if (defined(__CUDACC__) || defined(USE_CUDA)) && (defined(CU_VP))
	std::unique_ptr<BHcu::CudaTreeInfo>& cntrTree = W.getNonConstCuda().cntrTreeVP;
	
	switch(W.getPassport().numericalSchemes.velocityComputation.second)
	{
	case 1:
		
		if (W.getCurrentStep() == 0 || W.isAnyMovableOrDeformable())
		{
			cntrTree->MemoryAllocate((int)W.getCuda().n_CUDA_velVP);
			cntrTree->Update((int)W.getMeasureVP().getWakeVP().vtx.size(), W.getMeasureVP().getWakeVP().devVtxPtr);
			cntrTree->Build();
		}
		//T3.start();
		GPUCalcConvVeloToSetOfPointsFromWake(cntrTree, W.getMeasureVP().getWakeVP(), velocityRef, W.getNonConstMeasureVP().getNonConstDomainRadius(), true, false);
		//T3.stop();
		break;
	case 0:
		//T4.start();
		GPUCalcConvVeloToSetOfPointsFromWake(cntrTree, W.getMeasureVP().getWakeVP(), velocityRef, W.getNonConstMeasureVP().getNonConstDomainRadius(), true, false);
		//T4.stop();
		break;
	}
	

#else
	switch (W.getPassport().numericalSchemes.velocityComputation.second)
	{
	case 0:
		CalcConvVeloToSetOfPointsFromWake(W.getMeasureVP().getWakeVP(), velConvWake, W.getNonConstMeasureVP().getNonConstDomainRadius(), true, false);
		break;
	case 1:
		int order = W.getPassport().numericalSchemes.nbodyMultipoleOrder;
		double theta = W.getPassport().numericalSchemes.nbodyTheta;
		/// Как задавать размер ??? 
		W.getCntrTreeVP().controlCellSize = 128;

		W.getCntrTreeVP().Update(W.getMeasureVP().getWakeVP().vtx);
		W.getCntrTreeVP().Build();
		W.getCntrTreeVP().UpwardTraversal(W.getPassport().numericalSchemes.nbodyMultipoleOrder);
		W.getInflTreeWake().DownwardTraversalVorticesToPoints(W.getCntrTreeVP(), velConvWake, W.getNonConstMeasureVP().getNonConstDomainRadius(), theta, order, false, W.getPassport().wakeDiscretizationProperties.coefEpsAst);
	}
#endif	

	 
	
#if (defined(__CUDACC__) || defined(USE_CUDA)) && (defined(CU_VP))			
	switch (W.getPassport().numericalSchemes.velocityComputation.second)
	{
	case 0:
		//T5.start();
		W.getNonConstBoundary(0).GPUCalcConvVelocityToSetOfPointsFromSheets(W.getMeasureVP().getWakeVP(), velConvBou[0]);

		for (int s = 0; s < addWSize; ++s)
			velocityRef[s] += velConvWake[s];


		for (size_t bou = 0; bou < velConvBou.size(); ++bou)
			for (int j = 0; j < addWSize; ++j)
				velocityRef[j] += velConvBou[bou][j];
		//T5.stop();
		break;
	case 1:
		//T6.start();
		GPUCalcConvVelocityToSetOfPointsFromSheets(cntrTree, W.getMeasureVP().getWakeVP(), velocityRef);
		//T6.stop();
		break;
	}
#else
		switch (W.getPassport().numericalSchemes.velocityComputation.second)
		{
		case 0:
			for (int i = 0; i < (int)W.getNumberOfBoundary(); ++i)
				W.getNonConstBoundary(i).CalcConvVelocityToSetOfPointsFromSheets(W.getMeasureVP().getWakeVP(), velConvBou[i]);
			break;

		case 1:			
				CPUCalcConvVeloToSetOfPointsFromSheets(W.getCntrTreeVP(), velocityRef);
			break;
		}

		//Добавление влияния вихревого следа
		for (int i = 0; i < addWSize; ++i)
			velocityRef[i] += velConvWake[i];

		//Добавление влияния слоев при прямом расчете
		if (W.getPassport().numericalSchemes.velocityComputation.second == 0)
			for (size_t bou = 0; bou < velConvBou.size(); ++bou)
				for (int j = 0; j < addWSize; ++j)
					velocityRef[j] += velConvBou[bou][j];
#endif

		//std::cout << "calcV: " << T1.duration() << " " << T2.duration() << " " << T3.duration() << " " 
		//	<< T4.duration() << " " << T5.duration() << " " << T6.duration() << "\n";


}// CalcVeloToWakeVP()


void Velocity::CalcDiffVeloI1I2ToWakeFromWake(const WakeDataBase& pointsDb, const std::vector<double>& domainRadius, const WakeDataBase& vorticesDb, std::vector<double>& I1, std::vector<Point2D>& I2)
{
	CalcDiffVeloI1I2ToSetOfPointsFromWake(pointsDb, domainRadius, vorticesDb, I1, I2);
}//CalcDiffVeloI1I2ToWakeFromWake(...)

void Velocity::CalcDiffVeloI1I2ToWakeFromSheets(const WakeDataBase& pointsDb, const std::vector<double>& domainRadius, const Boundary& bnd, std::vector<double>& I1, std::vector<Point2D>& I2)
{
	CalcDiffVeloI1I2ToSetOfPointsFromSheets(pointsDb, domainRadius, bnd, I1, I2);
}//CalcDiffVeloI1I2ToWakeFromSheets(...)