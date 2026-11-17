/*--------------------------------*- VM2D -*-----------------*---------------*\
| ##  ## ##   ##  ####  #####   |                            | Version 1.14   |
| ##  ## ### ### ##  ## ##  ##  |  VM2D: Vortex Method       | 2026/03/06     |
| ##  ## ## # ##    ##  ##  ##  |  for 2D Flow Simulation    *----------------*
|  ####  ##   ##   ##   ##  ##  |  Open Source Code                           |
|   ##   ##   ## ###### #####   |  https://www.github.com/vortexmethods/VM2D  |
|                                                                             |
| Copyright (C) 2017-2026 I. Marchevsky, K. Sokol, E. Ryatina, A. Kolganova   |
*-----------------------------------------------------------------------------*
| File name: Wake2D.h                                                         |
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
\brief Заголовочный файл с описанием класса Wake
\author Марчевский Илья Константинович
\author Сокол Ксения Сергеевна
\author Рятина Евгения Павловна
\author Колганова Александра Олеговна
\version 1.14
\date 6 марта 2026 г.
*/

#ifndef WAKE2D_H
#define WAKE2D_H

#include "WakeDataBase2D.h"

namespace VM2D
{

	class Airfoil;
	class AirfoilGeometry;

	/*!
	\brief Класс, опеделяющий вихревой след (пелену)

	\author Марчевский Илья Константинович
	\author Сокол Ксения Сергеевна
	\author Рятина Евгения Павловна
	\author Колганова Александра Олеговна

	\version 1.14
	\date 6 марта 2026 г.
	*/
	class Wake : public WakeDataBase
	{
	private:
		/// Вектор потенциальных соседей для будущего коллапса
		std::vector<int> neighb;

		//static const int knb = 5;  //количество ближайших соседей
		std::vector<int> neighbNew;

	public:

		/// \brief Конструктор инициализации
		///
		/// \param[in] W_ константная ссылка на решаемую задачу	
		Wake(const World2D& W_)
			: WakeDataBase(W_)
		{
			collapseRightBorderParameter = 0.0;
			collapseScaleParameter = 1.0;
		};

		/// Деструктор
		~Wake() { };


		/// \brief Проверка пересечения вихрями следа профиля при перемещении
		///
		/// Исполняется сразу для всех вихрей в пелене, осуществляет проверку для отдельного профиля
		/// \n Вихри, попавшие внутрь профиля, получают нулевую циркуляцию, а их "бывшая" циркуляция передается в вектор gammaThrough в структуру данных профиля
		/// 
		/// \param[in] newPos ссылка на вектор из новых положений вихрей в вихревом следе
		/// \param[in] isMoves признак того, что профиль подвижный
		/// \param[in] oldAfl константная ссылка контролируемый профиль до перемещения (используется, если у профиля стоит признак того, что он движется)
		/// \param[in,out] afl ссылка на контролируемый профиль (происходит изменение afl->gammaThrough)
		void Inside(std::vector<Point2D>& newPos, std::vector<double>& newGam, Airfoil& afl, bool isMoves, const AirfoilGeometry& oldAfl);
		
		/// \brief Реструктуризация вихревого следа
		///
		/// Исполняется сразу для всех вихрей в пелене
		/// \n Вихри, находящиеся далеко от профилей, удаляются
		/// \n Вихри, которые сильно сблизились, коллапсируются		
		void Restruct();

		/// \brief Зануление далеко улетевших вихрей
		/// \return число вихрей в дальнем следе, которые занулены
		int RemoveFar();

		/// \brief Исключение нулевых и мелких вихрей
		/// \return число исключенных вихрей
		size_t RemoveZero();

		/// \brief Проверка проникновения точки через границу профиля
		/// 
		/// \param[in] newPos константная ссылка на смещенное (новое) положение
		/// \param[in] oldPos константная ссылка на несмещенное (старое) положение
		/// \param[in] afl константная ссылка на контролируемый профиль
		/// \param[out] panThrough номер "протыкаемой" панели
		/// return признак пересечения профиля
		bool MoveInside(const Point2D& newPos, const Point2D& oldPos, const Airfoil& afl, size_t& panThrough) const;

		/// \brief Проверка проникновения точки через границу профиля
		/// 
		/// \param[in] newPos константная ссылка на смещенное (новое) положение вихря
		/// \param[in] oldPos константная ссылка на несмещенное (старое) положение вихря
		/// \param[in] oldAfl константная ссылка на состояние контролируемого профиля до перемещения
		/// \param[in] afl константная ссылка на контролируемый профиль
		/// \param[out] panThrough номер "протыкаемой" панели
		/// return признак пересечения профиля
		bool MoveInsideMovingBoundary(const Point2D& newPos, const Point2D& oldPos, const AirfoilGeometry& oldAfl, const Airfoil& afl, size_t& panThrough) const;

		/// \brief Поиск ближайшего соседа
		/// \param[in] type тип коллапса: 
		/// - 0 --- без приоритета знаков
		/// - 1 --- коллапсировать только вихри разных знаков
		/// - 2 --- коллапсировать только вихри одного знака
		void GetPairs(int type);
		/// \todo Доделать 
		void GetPairsBS(int type);
		void GetPairsClosestNeib(int type);

		void GetPairsBH(int type);

#if defined(USE_CUDA)
		void GPUGetPairs(int type);
		void GPUGetPairsClosestNeib(int type);
#endif

		/// \brief Коллапс вихрей
		/// \param[in] type тип коллапса: 
		/// - 0 --- без приоритета знаков
		/// - 1 --- коллапсировать только вихри разных знаков
		/// - 2 --- коллапсировать только вихри одного знака
		/// \param[in] times число проходов алгоритма коллапса
		/// \return число зануленных вихрей
		int Collaps(int type, int times);
                int CollapsNew(int type, int times);
		int CollapsNewFast(int type, int times, std::vector<Vortex2D>& ri, std::vector<Vortex2D>& rj, std::vector<Point2D>& rnew, std::vector<std::pair<int, int>>& rindex);

		/// абсцисса, правее которой происходит линейный (вправо) рост радиуса коллапса
		double collapseRightBorderParameter;

		/// характерный масштаб, на котором происходит рост радиуса коллапса
		double collapseScaleParameter;

	};

}//namespace VM2D

#endif
