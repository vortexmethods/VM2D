#/*--------------------------------*- VM2D -*-----------------*---------------*\
| ##  ## ##   ##  ####  #####   |                            | Version 1.14   |
| ##  ## ### ### ##  ## ##  ##  |  VM2D: Vortex Method       | 2026/03/06     |
| ##  ## ## # ##    ##  ##  ##  |  for 2D Flow Simulation    *----------------*
|  ####  ##   ##   ##   ##  ##  |  Open Source Code                           |
|   ##   ##   ## ###### #####   |  https://www.github.com/vortexmethods/VM2D  |
|                                                                             |
| Copyright (C) 2017-2026 I. Marchevsky, K. Sokol, E. Ryatina, A. Kolganova   |
*-----------------------------------------------------------------------------*
| File name: LogStream.h                                                      |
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
\brief Заголовочный файл с описанием класса LogStream
\author Марчевский Илья Константинович
\author Сокол Ксения Сергеевна
\author Рятина Евгения Павловна
\author Колганова Александра Олеговна
\version 1.14
\date 6 марта 2026 г.
*/

#include <array>
#include <cstddef>
#include <initializer_list>
#include <stdexcept>
#include <utility>
#include <vector>

#include "numvector.h"

#ifndef INTERPOLATOR_H
#define INTERPOLATOR_H

namespace VMlib
{
	template <typename T, std::size_t N>
	class MultiArray {
	public:
		// sizes — ровно N размеров измерений
		template <typename... Sizes>
		explicit MultiArray(Sizes... sizes)
			: dims_{ static_cast<std::size_t>(sizes)... }
		{
			static_assert(sizeof...(Sizes) == N,
				"MultiArray: number of sizes must equal N");

			std::size_t total = 1;
			for (std::size_t d : dims_) total *= d;
			data_.resize(total);
		}

		// Доступ по N индексам: a(i, j, k, ...)
		template <typename... Idx>
		T& operator()(Idx... idx) {
			static_assert(sizeof...(Idx) == N,
				"MultiArray: number of indices must equal N");
			return data_[flatten(static_cast<std::size_t>(idx)...)];
		}

		template <typename... Idx>
		const T& operator()(Idx... idx) const {
			static_assert(sizeof...(Idx) == N,
				"MultiArray: number of indices must equal N");
			return data_[flatten(static_cast<std::size_t>(idx)...)];
		}

		const std::array<std::size_t, N>& dimensions() const { return dims_; }


		T& operator()(const std::array<int, N>& idx) {
			std::size_t flat = 0;
			for (std::size_t axis = 0; axis < N; ++axis)
				flat = flat * dims_[axis] + idx[axis];
			return data_[flat];
		}

		const T& operator()(const std::array<int, N>& idx) const {
			std::size_t flat = 0;
			for (std::size_t axis = 0; axis < N; ++axis)
				flat = flat * dims_[axis] + idx[axis];
			return data_[flat];
		}



	private:
		// Свёртка (C++17): idx_0 * stride_0 + idx_1 * stride_1 + ...
		template <typename... Idx>
		std::size_t flatten(Idx... idx) const {
			std::size_t result = 0;
			std::size_t i = 0;
			// fold expression over comma
			((result += static_cast<std::size_t>(idx) * stride(i++)), ...);
			// проверка границ (опционально, но полезно)
			// можно вынести в отдельный метод
			return result;
		}

		std::size_t stride(std::size_t axis) const {
			std::size_t s = 1;
			for (std::size_t k = axis + 1; k < N; ++k) s *= dims_[k];
			return s;
		}

		std::array<std::size_t, N> dims_{};
		std::vector<T> data_;
	};



	template<typename T>
	struct InterpolatorInitialization
	{
		std::vector<T> nodeValues;
		bool isGeomSeries;
		bool haveZero;
	};

	template<typename T, int m>
	class Interpolator
	{
	private:
		std::array<std::vector<T>, m> nodeValues;
		bool isGeomSeries[m];
		bool haveZero[m];

		T q[m]; //разность или знаменатель

		const MultiArray<T, m>& vals;

	public:
		Interpolator(const std::initializer_list<InterpolatorInitialization<T>>& init_, const MultiArray<T, m>& vals_)
			: vals(vals_)
		{
			int counter = 0;
			for (auto it = init_.begin(); it != init_.end(); ++it)
			{
				this->nodeValues[counter] = it->nodeValues;
				this->isGeomSeries[counter] = it->isGeomSeries;
				this->haveZero[counter] = it->haveZero;
				++counter;
			}

			for (int s = 0; s < m; ++s)
				q[s] = isGeomSeries[s] ? (nodeValues[s][2] / nodeValues[s][1]) : (nodeValues[s][2] - nodeValues[s][1]);
		}

		T operator()(const numvector<T, m>& r) const
		{
			int cell[m];
			T xi[m];

			for (int s = 0; s < m; ++s)
			{
				const std::vector<T>& val = nodeValues[s];

				if (r[s] < val[1])
					cell[s] = 0;
				else				
					cell[s] = isGeomSeries[s] ? (int)floor(log(r[s] / val[1]) / log(q[s])) + 1 \
						: (int)floor((r[s] - val[1]) / q[s]) + 1;

				xi[s] = (r[s] - val[cell[s]]) / (val[cell[s] + 1] - val[cell[s]]);
			}		
			
			constexpr unsigned nShapes = 1 << m;
			std::array<int, m> idxForShapes[nShapes];
			std::array<T, m> Lcoord[nShapes];

			for (unsigned u = 0; u < nShapes; ++u)
				for (int p = 0; p < m; ++p)
				{
					idxForShapes[u][p] = cell[p] + (bool)(u & (1 << p));
					Lcoord[u][p] = (u & (1 << p)) ? xi[p] : ((T)1 - xi[p]);
				}

			T result = (T)0;
			for (unsigned u = 0; u < nShapes; ++u)
			{
				T cft = (T)1;
				for (int p = 0; p < m; ++p)
				{
					//std::cout << "L(" << p << ") = " << Lcoord[u][p] << " ";
					cft *= Lcoord[u][p];
				}
					
				//std::cout << "val = " << vals(idxForShapes[u]) << "\n";
				result += cft * vals(idxForShapes[u]);
			}
			return result;
		}//operator ()


	};
}//namespace VMlib
#endif


	