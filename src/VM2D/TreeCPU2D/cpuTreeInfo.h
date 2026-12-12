/*--------------------------------*- VM2D -*-----------------*---------------*\
| ##  ## ##   ##  ####  #####   |                            | Version 1.14   |
| ##  ## ### ### ##  ## ##  ##  |  VM2D: Vortex Method       | 2026/03/06     |
| ##  ## ## # ##    ##  ##  ##  |  for 2D Flow Simulation    *----------------*
|  ####  ##   ##   ##   ##  ##  |  Open Source Code                           |
|   ##   ##   ## ###### #####   |  https://www.github.com/vortexmethods/VM2D  |
|                                                                             |
| Copyright (C) 2017-2026 I. Marchevsky, K. Sokol, E. Ryatina, A. Kolganova   |
*-----------------------------------------------------------------------------*
| File name: cpuTreeInfo.h                                                    |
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
\brief Заголовок класса дерева для реализации быстрых алгоритмов на CPU
\author Марчевский Илья Константинович
\author Сокол Ксения Сергеевна
\author Рятина Евгения Павловна
\author Колганова Александра Олеговна
\version 1.14
\date 6 марта 2026 г.
*/

#ifndef CPUTREEINFO_H
#define CPUTREEINFO_H

#include "Vortex2D.h"
#include "Gpudefs.h"
#include "cpuRadixSorter.h"

namespace VM2D
{ 
    ///*!    
    //\brief Структура, хранящая данные и указатели на массивы на CPU для оптимизации итерационного решения СЛАУ на CPU
    //
    //\author Марчевский Илья Константинович
    //\author Сокол Ксения Сергеевна
    //\author Рятина Евгения Павловна
    //\author Колганова Александра Олеговна
    //
    //\Version 1.14
    //\date 6 марта 2026 г.
    //*/
    //struct infoForMatVecMul
    //{
    //    std::vector<int> nClosePanels;    ///количество листьев дерева (панелей), находящихся в ближней зоне
    //    std::vector<int> nFarCells;       ///количество ячеек, находящихся в дальней зоне

    //    std::vector<int> closePrefixSum;  ///префиксная сумма для ближней зоны
    //    std::vector<int> farPrefixSum;    ///префиксная сумма для дальней зоны

    //    Point2D* i00D; ///указатель на GPU, хранящий влияние панелей из ближней зоны
    //    Point2D* i01D; ///аналог i00D, но используется для кусочно-линейной схемы
    //    Point2D* i10D; ///аналог i00D, но используется для кусочно-линейной схемы
    //    Point2D* i11D; ///аналог i00D, но используется для кусочно-линейной схемы

    //    int* nClosePanelsD;     ///количество листьев дерева (панелей), находящихся в ближней зоне
    //    int* nFarCellsD;        ///количество ячеек, находящихся в дальней зоне

    //    int* closeCellsIdxD;    ///индексы ячеек ближней зоны
    //    int* farCellsIdxD;      ///индексы ячеек дальней зоны

    //    int* closePrefixSumD;  ///префиксная сумма для ближней зоны
    //    int* farPrefixSumD;    ///префиксная сумма для дальней зоны
    //};


    /*!
    \brief Класс, определяющий структуры дерева для быстрых методов при их реализации на CPU

    \author Марчевский Илья Константинович
    \author Сокол Ксения Сергеевна
    \author Рятина Евгения Павловна
    \author Колганова Александра Олеговна

    \version 1.14
    \date 6 марта 2026 г.
    */

    class CpuTreeInfo
    {
    public:
        int controlLevel;

        /// Если больше нуля, контрольные ячейки выбираются не по уровню controlLevel, а как наибольшие ячейки, содержащие не более controlCellSize объектов
        //KFU
        int controlCellSize = 0;
        std::vector<Point2D> object;
        std::vector<double> gamma;
        std::vector<double> sigma;


        //Интенсивности свободного вихревого слоя
        std::vector<double> freeVortex;
        std::vector<double> freeVortexLin;

        //Интенсивности присоединенного вихревого слоя
        std::vector<double> attachedVortex;
        std::vector<double> attachedVortexLin;

        //Интенсивности присоединенного слоя источников
        std::vector<double> attachedSource;
        std::vector<double> attachedSourceLin;

        //Длины панелей
        std::vector<double> panelLength;


        tree_T treeType;
        object_T objectType;         
        scheme_T schemeType;

        std::vector<int> mass;	//массы (единица для точечного вихря, число вихрей для ячейки)

        Point2D maxr, minr;       //габаритный прямоугольник
        std::vector<Point2D> moms;//мультипольные моменты всех ячеек; хранятся в виде <mom_0x, mom_0y=0, mom_1x, mom_1y, ..., mom_px, mom_py>, <для второй ячейки> ...
        std::vector<Point2D> panelMoms; //Собственные моменты панелей
        std::vector<Point2D> ED;  //к-ты локальных разложений

        //For Morton tree
        std::vector<unsigned int> mortonCodesKeyUnsort;
        std::vector<unsigned int> mortonCodesKey;

        std::vector<int> mortonCodesIdxUnsort; //0 1 2 3 ... nbodies-1		
        std::vector<int> mortonCodesIdx;

        std::vector<int> levelUnsort;
        std::vector<int> levelSort;

        std::vector<int> indexUnsort;   //0 1 2 3 ... nbodies-2
        std::vector<int> indexSort; 
        std::vector<int> indexSortT;

        std::vector<int> indexControlCells;

        std::vector<Point2D> center;       //Положения внутренних узлов в дерева Карраса
        std::vector<Point4D> lowerupper;   //Левый нижний и правый верхний углы ячейки
        std::vector<Point4D> gabForLeaves; //Левый нижний и правый верхний углы листа

        std::vector<int> parent;     //Номер ячейки-родителя
        std::vector<std::pair<int, int>> child;  //Потомки внутренних ячеек (в одной ячейке храним сразу два целых числа)
        std::vector<std::pair<int, int>> range;  //Диапазон частиц во внутренней ячейке (в одной ячейке храним сразу два целых числа)

        //infoForMatVecMul matVecMulInfo;

        OptimizedRadixSorter<int> codesSorter;
        OptimizedRadixSorter<int> levelSorter;

        CpuTreeInfo(tree_T treeType_, object_T objectType_, scheme_T schemeType_);
        ~CpuTreeInfo();

        void CalcPanelMoments(int idx, int order, Point2D* mom) const;
        float Update(const std::vector<Vortex2D>& vtx, int cntrLev = 0);

        float UpdatePanelGeometry(const std::vector<std::pair<Point2D, Point2D>>& panels, int cntrLev = 0);
        void UpdatePanelFreeVortexIntensity(const std::vector<double>& freeSheet, const std::vector<double>& freeSheetLin = {});//обнуление attachedVortex, обновление freeVortex
        void UpdatePanelAttachedVortexIntensity(const std::vector<double>& attachedSheet, const std::vector<double>& attachedSheetLin = {});//обнуление freeVortex, обновление attachedVortex
        void UpdatePanelFreeAndAttachedVortexIntensity(const std::vector<double>& freeSheet, const std::vector<double>& attachedSheet,
                                                       const std::vector<double>& freeSheetLin = {}, const std::vector<double>& attachedSheetLin = {}); //обновление freeVortex и attachedVortex
        void UpdatePanelAttachedSourceIntensity(const std::vector<double>& sourceSheet, const std::vector<double>& sourceSheetLin = {}); //обновление attachedVortex

        void RadixSortMortonCodes();
        void RadixSortInternalCells();

        int Delta(int i, int j) const;
        //void Summ12();
#include <SummHeader.h>

        void CalcAABB();
        float Build();
        float UpwardTraversal(int order);

        float DownwardTraversalVorticesToPoints(CpuTreeInfo& cntrTree, std::vector<Point2D>& vel, std::vector<double>& epsast, double theta, int order, bool calcRadius, double coefEpsAst) const;
        float DownwardTraversalClosestPanelToPoints(CpuTreeInfo& cntrTree, std::vector<std::pair<int, double>>& indexPnlDist, bool findOnlyInside, double* pseudonormals) const;
        float DownwardTraversalClosestPointToPoints(CpuTreeInfo& cntrTree, std::vector<int>& near) const;

        float DownwardTraversalVorticesToPanels(CpuTreeInfo& cntrTree, std::vector<double>& rhs, std::vector<double>& rhsLin, double theta, int order) const;
        float DownwardTraversalPanelsToPoints(CpuTreeInfo& cntrTree, std::vector<Point2D>& vel, double theta, int order) const;

        void SaveTreeTopology(const std::string& fileName);

//        float DownwardTraversalVorticesToPoints(CudaTreeInfo& cntrTree, Point2D* velD, double* epsastD, double eps2, double theta, int order, bool calcRadius);
//        float DownwardTraversalVorticesToPanels(CudaTreeInfo& cntrTree, double* rhsD, double* rhsLinD, double theta, int order);
//        float DownwardTraversalPanelsToPoints(CudaTreeInfo& cntrTree, Point2D* velD, double eps2, double theta, int order);
//        float DownwardTraversalGMRES(double* resD, double* resLinD, double theta, int order, int iter);

//        float I1I2CalculationWrapper(double minRd, double* __restrict I1D, Point2D* __restrict I2D, double* __restrict epsastD);
//        float I0I3CalculationWrapper(double minRd, float* __restrict I0D, Point2Df* __restrict I3D, double* __restrict epsastD, const double* __restrict meanEpsD, int nPan, double* __restrict panD, double* __restrict visstrD);
//        void RadixSortMortonCodes(int beginBit = 0, int endBit = 2 * codeLength);
//        void RadixSortInternalCells(int beginBit = 0, int endBit = 2 * codeLength);
    };

}


#endif