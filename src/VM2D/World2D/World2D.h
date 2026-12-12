/*--------------------------------*- VM2D -*-----------------*---------------*\
| ##  ## ##   ##  ####  #####   |                            | Version 1.14   |
| ##  ## ### ### ##  ## ##  ##  |  VM2D: Vortex Method       | 2026/03/06     |
| ##  ## ## # ##    ##  ##  ##  |  for 2D Flow Simulation    *----------------*
|  ####  ##   ##   ##   ##  ##  |  Open Source Code                           |
|   ##   ##   ## ###### #####   |  https://www.github.com/vortexmethods/VM2D  |
|                                                                             |
| Copyright (C) 2017-2026 I. Marchevsky, K. Sokol, E. Ryatina, A. Kolganova   |
*-----------------------------------------------------------------------------*
| File name: World2D.h                                                        |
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
\brief Заголовочный файл с описанием класса World2D
\author Марчевский Илья Константинович
\author Сокол Ксения Сергеевна
\author Рятина Евгения Павловна
\author Колганова Александра Олеговна
\version 1.14
\date 6 марта 2026 г.
*/

#ifndef WORLD2D_H
#define WORLD2D_H

#include "Gpu2D.h"
#include "WorldGen.h"
#include "Passport2D.h"
#include "Velocity2D.h"
#include "cpuTreeInfo.h"


namespace VM2D
{
	class Airfoil;
	class AirfoilGeometry;
	class Boundary;
	class MeasureVP;
	class Mechanics;
	class Passport;
	class Times;
	class TimersGen;
	class Velocity;	
	class Wake;
	class WakeDataBase;
	class GmresSolver;

	/*!
	\brief Класс, опеделяющий текущую решаемую задачу

	\author Марчевский Илья Константинович
	\author Сокол Ксения Сергеевна
	\author Рятина Евгения Павловна
	\author Колганова Александра Олеговна

	\version 1.14
	\date 6 марта 2026 г.
	*/
	class World2D : public VMlib::WorldGen
	{
	private:
		/// Список умных указателей на обтекаемые профили
		std::vector<std::unique_ptr<Airfoil>> airfoil;

		/// Список умных указателей на обтекаемые профили для сохранения старого положения
		std::vector<std::unique_ptr<AirfoilGeometry>> oldAirfoil;

		/// Список умных указателей на формирователи граничных условий на профилях
		std::vector<std::unique_ptr<Boundary>> boundary;

		/// Список номеров, с которых начинаются элементы правой части (или матрицы) системы для профилей
		std::vector<size_t> dispBoundaryInSystem;

		/// Список умных указателей на типы механической системы для каждого профиля
		std::vector<std::unique_ptr<Mechanics>> mechanics;

		/// Умный укзатель на объект, определяющий методику вычисления скоростей
		std::unique_ptr<Velocity> velocity;

		/// Умный указатель на вихревой след
		std::unique_ptr<Wake> wake;

		/// Умный указатель на источники
		std::unique_ptr<WakeDataBase> source;

		/// Умный указатель на алгоритм вычисления полей скоростей и давления (для сохранения в файл)
		std::unique_ptr<MeasureVP> measureVP;

public:	
		/// Указатель на итерационный солвер
		std::unique_ptr<GmresSolver> Gmres;

		mutable int gabb;
		mutable int check01;
		mutable int check02;
		mutable int checkPan;

		/// Деревья для быстрого метода
		std::unique_ptr<CpuTreeInfo> inflTreeWake;
		std::unique_ptr<CpuTreeInfo> cntrTreeWake;
		std::unique_ptr<CpuTreeInfo> cntrTreeVP;
		std::unique_ptr<CpuTreeInfo> cntrTreePnl;

		//Влияющие деревья панелей
		std::unique_ptr<CpuTreeInfo> inflTreePnlVortex;
		std::unique_ptr<CpuTreeInfo> inflTreePnlSource;

		//для вспомогательных операций
		std::unique_ptr<CpuTreeInfo> auxTreePnl;
	private:
		/// Матрица системы
		Eigen::MatrixXd matrReord;

		/// Матрица, состоящая из пар матриц, в которых хранятся касательные и нормальные компоненты интегралов от ядра
		std::vector<std::vector<std::pair<Eigen::MatrixXd, Eigen::MatrixXd>>> IQ;

		/// Обратная матрица
		Eigen::MatrixXd invMatr;

		/// Признак использования обратной матрицы
		bool useInverseMatrix;

		/// Правая часть системы
		Eigen::VectorXd rhsReord;

		/// Решение системы
		Eigen::VectorXd sol;

		/// Константная ссылка на паспорт конкретного расчета
		const Passport& passport;

		/// Объект, управляющий графическим ускорителем
		mutable Gpu cuda;

	public:

		/// Возврат текущей скорости набегающего потока
		Point2D getV0() const
		{
			return passport.physicalProperties.V0(getCurrentTime());
		}

		/// Возврат признака того, что хотя бы один из профилей подвижный
		bool isAnyMovable() const;

		/// Возврат признака того, что хотя бы один из профилей подвижный или деформируемый
		bool isAnyMovableOrDeformable() const;

		/// \brief Возврат константной ссылки на объект профиля
		///
		/// \param[in] i номер профиля, константная ссылка на который возвращается
		/// \return константную ссылку на i-й профиль
		const Airfoil& getAirfoil(size_t i) const { return *airfoil[i]; };

		/// \brief Возврат константной ссылки на объект старого профиля
		///
		/// \param[in] i номер старого профиля, константная ссылка на который возвращается
		/// \return константную ссылку на i-й старый профиль
		const AirfoilGeometry& getOldAirfoil(size_t i) const { return *oldAirfoil[i]; };

		/// \brief Возврат неконстантной ссылки на объект профиля
		///
		/// \param[in] i номер профиля, неконстантная ссылка на который возвращается
		/// \return неконстантную ссылку на i-й профиль
		Airfoil& getNonConstAirfoil(size_t i) const { return *airfoil[i]; };

		/// \brief Возврат количества профилей в задаче
		///
		/// \return количество профилей в задаче
		size_t getNumberOfAirfoil() const { return airfoil.size(); };

		/// \brief Возврат константной ссылки на объект граничного условия
		///
		/// \param[in] i номер граничного условия, константная ссылка на которое возвращается
		/// \return константную ссылку на i-е граничное условие
		const Boundary& getBoundary(size_t i) const { return *boundary[i]; };

		/// \brief Возврат неконстантной ссылки на объект граничного условия
		///
		/// \param[in] i номер граничного условия, неконстантная ссылка на которое возвращается
		/// \return неконстантную ссылку на i-е граничное условие
		Boundary& getNonConstBoundary(size_t i) const { return *boundary[i]; };

		/// \brief Возврат количества граничных условий в задаче
		///
		/// \return количество граничных условий в задаче
		size_t getNumberOfBoundary() const { return boundary.size(); };

		/// \brief Возврат смещения в системе dispBoundaryInSystem
		///
		/// \param[in] i номер граничного условия, константная ссылка на которое возвращается
		/// \return константную ссылку на i-е граничное условие
		size_t getDispBoundaryInSystem(size_t i) const { return dispBoundaryInSystem[i]; };

		/// \brief Возврат константной ссылки на measureVP
		///
		/// \return константную ссылку на вихревой след
		const MeasureVP& getMeasureVP() const { return *measureVP; };

		/// \brief Возврат неконстантной ссылки на measureVP
		///
		/// \return неконстантную ссылку на вихревой след
		MeasureVP& getNonConstMeasureVP() const { return *measureVP; };

		/// \brief Возврат константной ссылки на объект механики
		///
		/// \param[in] i номер механики, константная ссылка на который возвращается
		/// \return константную ссылку на i-ю механику
		const Mechanics& getMechanics(size_t i) const { return *mechanics[i]; };

		/// \brief Возврат неконстантной ссылки на объект механики
		///
		/// \param[in] i номер механики, константная ссылка на который возвращается
		/// \return неконстантную ссылку на i-ю механику
		Mechanics& getNonConstMechanics(size_t i) const { return *mechanics[i]; };

		const std::vector<std::unique_ptr<Mechanics>>& getMechanicsVector() const { return mechanics; };

		/// \brief Возврат константной ссылки на вихревой след
		///
		/// \return константную ссылку на вихревой след
		const Wake& getWake() const { return *wake; };

		/// \brief Возврат неконстантной ссылки на вихревой след
		///
		/// \return неконстантную ссылку на вихревой след
		Wake& getNonConstWake() const { return *wake; };

		CpuTreeInfo& getInflTreeWake() const { return *inflTreeWake; };
		CpuTreeInfo& getCntrTreeWake() const { return *cntrTreeWake; };
		CpuTreeInfo& getAuxTreePnl() const { return *auxTreePnl; };
		CpuTreeInfo& getCntrTreeVP() const { return *cntrTreeVP; };
		CpuTreeInfo& getCntrTreePnl() const { return *cntrTreePnl; }
		CpuTreeInfo& getInflTreePnlVortex() const { return *inflTreePnlVortex; };
		CpuTreeInfo& getInflTreePnlSource() const { return *inflTreePnlSource; };

		/// \brief Возврат константной ссылки на источники в области течения
		///
		/// \return константную ссылку на источники в области течения
		const WakeDataBase& getSource() const { return *source; };

		/// \brief Возврат константной ссылки на объект для вычисления скоростей
		///
		/// \return константную ссылку на объект для вычисления скоростей
		const Velocity& getVelocity() const { return *velocity; };

		/// \brief Возврат неконстантной ссылки на объект для вычисления скоростей
		///
		/// \return неконстантную ссылку на объект для вычисления скоростей
		Velocity& getNonConstVelocity() const { return *velocity; };

		/// \brief Возврат константной ссылки на паспорт
		///
		/// \return константную ссылку на паспорт
		const Passport& getPassport() const { return passport; };

		/// \brief Возврат неконстантной ссылки на паспорт
		///
		/// \return неконстантную ссылку на паспорт
		Passport& getNonConstPassport() const { return const_cast<Passport&>(passport); };

		/// \brief Возврат константной ссылки на объект, связанный с видеокартой (GPU)
		///
		/// \return константную ссылку на объект, связанный с видеокартой (GPU)
		const Gpu& getCuda() const { return cuda; };

		/// \brief Возврат неконстантной ссылки на объект, связанный с видеокартой (GPU)
		///
		/// \return неконстантную ссылку на объект, связанный с видеокартой (GPU)
		Gpu& getNonConstCuda() const { return cuda; };

		/// \brief Возврат константной ссылки на объект, связанный с матрицей интегралов от (r-xi)/|r-xi|^2
		///
		/// \return константную ссылку на объект, связанный с матрицей интегралов от (r-xi)/|r-xi|^2
		const std::pair<Eigen::MatrixXd, Eigen::MatrixXd>& getIQ(size_t i, size_t j) const { return IQ[i][j]; };

		/// \brief Возврат ссылки на временную статистику выполнения шага расчета по времени
		///
		/// \return ссылку на временную статистику выполнения шага расчета по времени
		VMlib::TimersGen& getTimers() const { return *timers; };

		bool ifDivisible(int val) const { return ((val > 0) && (!(currentStep % val))); };

		/// \brief Решение системы линейных алгебраических уравнений
		///
		/// Вызывается в Step()		
		void SolveLinearSystem();

		/// \brief Заполнение матрицы, состоящей из интегралов от (r-xi) / |r-xi|^2
		///
		/// Вызывается в Step()
		void FillIQ();

		/// \brief Заполнение матрицы системы для всех профилей
		///
		/// Вызывается в Step()		
		void FillMatrixAndRhs();

		/// \brief Вычисляем размер матрицы и резервируем память под нее и под правую часть
		///
		/// Вызывается в Step()		
		void ReserveMemoryForMatrixAndRhs();

		/// \brief Вычисление скоростей (и конвективных, и диффузионных) вихрей (в пелене и виртуальных), а также в точках вычисления VP 
		///
		/// Вызывается в Step()
		void CalcVortexVelo();
#ifdef TURB
		void CalcVeloDifference(std::vector<double>& nut) const;
#endif
		/// \brief Вычисление скоростей панелей и интенсивностей присоединенных слоев вихрей и источников
		///
		/// Вызывается в Step()
		void CalcPanelsVeloAndAttachedSheets();

		/// \brief Набор матрицы, правой части и решение СЛАУ
		///
		/// Вызывается в Step()
		void CalcAndSolveLinearSystem();

		/// \brief Вычисляем новые положения вихрей (в пелене и виртуальных)
		///
		/// Вызывается в Step()
		/// \param[out] newPos новые позиции вихрей
		void MoveVortexes(std::vector<Point2D>& newPos, std::vector<double>& newGam, std::vector<double>* nutPtr = nullptr);

		/// \brief Проверка проникновения вихрей внутрь  профиля
		///
		/// Вызывается в Step()
		/// \param[in] newPos новые позиции вихрей
		/// \param[in] oldAirfoil константная ссылка на вектор из умных указателей на старые положения профилей
		void CheckInside(std::vector<Point2D>& newPos, std::vector<double>& newGam, const std::vector<std::unique_ptr<AirfoilGeometry>>& oldAirfoil);

		/// \brief Перемещение вихрей и профилей на шаге
		///
		/// Вызывается в Step()
		void WakeAndAirfoilsMotion(bool dynamics, std::vector<double>* nutPtr = nullptr);


		/// \brief Конструктор
		///
		/// \param[in] passport_ константная ссылка на паспорт расчета
		World2D(const VMlib::PassportGen& passport_);

		/// Деструктор
		~World2D() {};

		/// Метод-обертка для вызова метода генерации заголовка файла нагрузок и заголовка файла положения (последнее --- если профиль движется) 
		/// \param[in] mechanicsNumber номер профиля, для которого генерируется заголовок файла
		void GenerateMechanicsHeader(size_t mechanicsNumber);



		// Реализация виртуальных функций
		virtual void Step() override;
		//virtual void ZeroStep() override;

		VMlib::vmTimer timerInitialBuild;
		VMlib::vmTimer timerRhs;
		VMlib::vmTimer timerFillMatrix;
		VMlib::vmTimer timerSlaeSolve;

		VMlib::vmTimer timerConvVelo;
		VMlib::vmTimer timerInside;
		VMlib::vmTimer timerMerging;
	};

}//namespace VM2D

#endif

