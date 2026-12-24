#ifndef MATRIX_HPP
#define MATRIX_HPP

#include <stdexcept>
#include <vector>
#include <utility>
#include <cmath>
#include <cassert>

/** @brief Matrix like element access interface. */
template <typename TElement>
struct IMatrixLike {

    // TODO: add concept constrain to TElement
    
    virtual const TElement& operator()(size_t i, size_t j) const = 0;
    virtual TElement&       operator()(size_t i, size_t j)       = 0;

    virtual size_t GetRowCount() const = 0;
    virtual size_t GetColCount() const = 0;
    // virtual std::tuple<size_t, size_t> GetShape() const { return std::tie(GetRowCount(), GetColCount()); } 

    bool IsSquare() const { return GetRowCount() == GetColCount(); }

    // TODO: row/col/el iterators

    virtual ~IMatrixLike() = default;
	
	bool operator==(const IMatrixLike<TElement>& other) {
		if (this->GetRowCount() != other.GetRowCount() || this->GetColCount() != other.GetColCount())
			return false;
		
		for (size_t i = 0; i < this->GetRowCount(); ++i) {
			for (size_t j = 0; j < this->GetColCount(); ++j) {
				if ((*this)(i, j) != other(i, j)) return false;
			}
		}
		
		return true;
	}
};

/** @brief Row-major matrix. */
template <typename TElement>
struct Matrix : public IMatrixLike<TElement> {

    size_t row_count_;
    size_t col_count_;
    std::vector<TElement> data_;

    Matrix() : row_count_(0), col_count_(0), data_() {}

    Matrix(size_t row_count, size_t col_count) 
    : row_count_(row_count), col_count_(col_count), data_(row_count * col_count) { /* TODO: check input */ }

	Matrix(size_t row_count, const std::vector<TElement>& reference)
	: row_count_(row_count), col_count_(reference.size() / row_count_), data_(reference) {
		assert(data_.size() % row_count_ == 0);
		// TODO: forward reference / introduce reshape API
	}
	
    size_t GetRowCount() const override { return row_count_; }
    size_t GetColCount() const override { return col_count_; }

    const TElement& operator()(size_t i, size_t j) const override {
        return data_[i * col_count_ + j];
    };

    TElement&       operator()(size_t i, size_t j) override {
        return const_cast<TElement&>(std::as_const(*this)(i, j));
    };

    // TODO: move-copy constructor, asign op
};

/** @brief Sub-matrix view with `Materialize` method to obtain a slice. */
template <typename TElement>
struct SubMatrixView : public IMatrixLike<TElement> {

    Matrix<TElement>& original;
    size_t from_row;
    size_t from_col;
    size_t delta_row;
    size_t delta_col;

    SubMatrixView(Matrix<TElement>& original, size_t from_row, size_t from_col, size_t delta_row, size_t delta_col) 
    : original(original), from_row(from_row), from_col(from_col), delta_row(delta_row), delta_col(delta_col) {}

    size_t GetRowCount() const override { return delta_row; }
    size_t GetColCount() const override { return delta_col; }

    size_t GetInitialIndex() const { return from_row * original.GetColCount() + from_col; }

    const TElement& operator()(size_t i, size_t j) const override {
        // TODO: assert that no out of range?
        return original.data_[GetInitialIndex() + i * original.GetColCount() + j];
    };

    TElement&       operator()(size_t i, size_t j) override {
        return const_cast<TElement&>(std::as_const(*this)(i, j));
    };

	/*
    Matrix<TElement> Materialize() const {
        Matrix<TElement> res{GetRowCount(), GetColCount()};
        for (size_t i = 0; i < GetRowCount(); ++i) {
            for (size_t j = 0; j < GetColCount(); ++j) {
                res(i, j) = (*this)(i, j);
            }
        }

        return std::move(res);
    }
	*/ // SEE TRANSPOSE VIEW
};

template <typename TElement>
struct TransposedMatrixView : IMatrixLike<TElement> {
	
	IMatrixLike<TElement>& original;
	
	TransposedMatrixView(IMatrixLike<TElement>& original) 
	: original(original) {}
	
	size_t GetRowCount() const override { return original.GetColCount(); }
	size_t GetColCount() const override { return original.GetRowCount(); }
	
	const TElement& operator()(size_t i, size_t j) const override {
		return original(j, i);
	};

	TElement&       operator()(size_t i, size_t j) override {
	    return const_cast<TElement&>(std::as_const(*this)(i, j));
	};
	
	// TODO: add IMatrixView interface with materialize method...
	// yet copy-paste from SubMatrixView
	/*
	Matrix<TElement> Materialize() const {
        Matrix<TElement> res{GetRowCount(), GetColCount()};
        for (size_t i = 0; i < GetRowCount(); ++i) {
            for (size_t j = 0; j < GetColCount(); ++j) {
                res(i, j) = (*this)(i, j);
            }
        }

        return std::move(res);
    }
	*/
	
	// FIXME: Materialize cause memory error
};
 
// TODO: reshape method
// TODO: like some matrix constructors

template <typename TElement>
Matrix<TElement> operator+(const IMatrixLike<TElement>& A, const IMatrixLike<TElement>& B) {
    assert(A.GetColCount() == B.GetColCount() && A.GetRowCount() == B.GetRowCount());

    Matrix<TElement> C{A.GetRowCount(), A.GetColCount()};
    for (size_t i = 0; i < A.GetRowCount(); ++i) {
        for (size_t j = 0; j < A.GetColCount(); ++j) {
            C(i, j) = A(i, j) + B(i, j);
        }
    }

    return C;
}

template <typename TElement>
Matrix<TElement> operator*(const IMatrixLike<TElement>& A, const IMatrixLike<TElement>& B) {
    assert(A.GetColCount() == B.GetRowCount());

    Matrix<TElement> C{A.GetRowCount(), B.GetColCount()};
    for (size_t i = 0; i < A.GetRowCount(); ++i) {
        for (size_t j = 0; j < A.GetColCount(); ++j) {
            C(i, j) = 0;
            for (size_t k = 0; k < A.GetColCount(); ++k) {
                C(i, j) += A(i, k) * B(k, j);
            }
        }
    }

    return C;
}

namespace matrix_ops {

    /** 
     * @brief Save matrixes `A` and `B` product in existing `out`.
     * @warning `out` cant be neither A or B. 
     */
    template <typename TElement>
    void Product(const IMatrixLike<TElement>& A, const IMatrixLike<TElement>& B, IMatrixLike<TElement>& out) {
        assert(A.GetColCount() == B.GetRowCount());
        assert(out.GetRowCount() == A.GetRowCount() && out.GetColCount() == B.GetColCount());
        for (size_t i = 0; i < A.GetRowCount(); ++i) {
            for (size_t j = 0; j < B.GetColCount(); ++j) {
                out(i, j) = TElement{};
                for (size_t k = 0; k < A.GetColCount(); ++k) {
                    out(i, j) += A(i, k) * B(k, j);
                }
            }
        }
    }

	/** 
	 * @brief Save matrix `A` and vector `x` product in existing `out` vector.
	 * @warning `out` cant be `x`. 
	 */
	template <typename TElement>
	void Product(const IMatrixLike<TElement>& A, const std::vector<TElement>& x, std::vector<TElement>& out) {
	    assert(A.GetColCount() == x.size());
		assert(out.size() == A.GetRowCount());
		for (size_t i = 0; i < A.GetRowCount(); ++i) {
			out[i] = TElement{}; 
			for (size_t j = 0; j < A.GetColCount(); ++j) {
				out[i] += A(i, j) * x[j];
			}
		}
	}
	 
	// WARNING: assume that TElement{} creates `zero`
	   
    /** 
     * @brief Save matrixes `A` and `B` element-wise sum in existing `out`.
     * @note `out` can be `A` or `B` (in-place operation)
     */
    template <typename TElement>
    void Sum(const IMatrixLike<TElement>& A, const IMatrixLike<TElement>& B, IMatrixLike<TElement>& out) {
        assert(A.GetRowCount() == B.GetRowCount());
        assert(A.GetColCount() == B.GetColCount());
        assert(out.GetRowCount() == A.GetRowCount());
        assert(out.GetColCount() == A.GetColCount()); // TODO: add GetShape with tuple...

        for (size_t i = 0; i < out.GetRowCount(); ++i)
            for (size_t j = 0; j < out.GetColCount(); ++j)
                out(i, j) = A(i, j) + B(i, j);                
    }

	// TODO: rewrite operator overloading with this functions
	
	
	template <typename TElement>
	void CholeskyFactor(const IMatrixLike<TElement>& A, IMatrixLike<TElement>& L) {
		// assert(A is SPD)
		assert(A.IsSquare() && L.IsSquare());
		assert(A.GetRowCount() == L.GetRowCount());
		
		for (int i = 0; i < L.GetRowCount(); ++i) {
			for (int j = 0; j < L.GetColCount(); ++j) {
				if (i < j)       L(i, j) = 0;
				else if (i == j) {
					TElement squared_sum{};
					for (int k = 0; k <= i - 1; ++k) squared_sum += L(i, k) * L(i, k);
					if (A(i, j) - squared_sum <= 0) throw std::runtime_error("SPD property broken for matrix A");
					L(i, i) = std::sqrt(A(i, i) - squared_sum);
				}
				else {
					TElement sum{};
					for (int k = 0; k <= j - 1; ++k) sum += L(i, k) * L(j, k);
					L(i, j) = (A(i, j) - sum) / L(j, j);
				}
			}
		}
		
		// FIXME: size_t vs int and boundaries...
	}

	template <typename TElement>
	void InverseTriangular(const IMatrixLike<TElement>& T, IMatrixLike<TElement>& inv_T) {
		assert(T.IsSquare() && inv_T.IsSquare());
		assert(T.GetRowCount() == inv_T.GetRowCount());
		
		for (int k = 0; k < inv_T.GetColCount(); ++k) {
			for (int i = 0; i < inv_T.GetRowCount(); ++i) {
				if (i < k)       inv_T(i, k) = TElement{};   // i.e. zero
				else if (i == k) {
					inv_T(k, k) = 1 / T(k, k);  // FIXME:
					if (!std::isfinite(inv_T(k, k))) throw std::invalid_argument("Triangular has zero on diagonal");
				}
				else {
					TElement sum{};
					for (int p = k; p <= i - 1; ++p) sum += T(i, p) * inv_T(p, k);
					inv_T(i, k) = -sum / T(i, i);
				} 
			}
		}
	}

	template <typename TElement>
	void CholeskyInverse(const IMatrixLike<TElement>& A, IMatrixLike<TElement>& inv_A) {
		assert(A.IsSquare());
		assert(inv_A.IsSquare() && inv_A.GetRowCount() == A.GetRowCount());
		
		// TODO: special triangular matrix view
		
		Matrix<TElement> L(A.GetRowCount(), A.GetColCount()), 
		             inv_L(L.GetRowCount(), L.GetRowCount());
		CholeskyFactor(A, L);
		InverseTriangular(L, inv_L);
		matrix_ops::Product(TransposedMatrixView<TElement>(inv_L), inv_L, inv_A);		
	}
	
};

// TODO: row-col access for matrixes

using Mat = Matrix<double>;
// using MatView = ...
using SubMatView = SubMatrixView<double>;
using TransposeMatView = TransposedMatrixView<double>;

#endif 

