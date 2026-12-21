#include <iostream>
#include <vector>
#include <math/matrix.hpp>

template <typename TElement>
std::ostream& operator<<(std::ostream& stream, const IMatrixLike<TElement>& mat) {
    stream << "Matrix " << mat.GetRowCount() << 'x' << mat.GetColCount() << std::endl;
    for (size_t i = 0; i < mat.GetRowCount(); ++i) {
        for (size_t j = 0; j < mat.GetColCount(); ++j) {
            stream << mat(i, j) << ' ';
        }
        stream << '\n';
    }

    return stream;
}

// FIXME: copy-pasted again...

int main() {
	
	std::vector<Mat> cases = {
		{2, {2., 0, 0, 5}}, 
		{2, {1., 0, 0, 1}}, 
		{2, {4., 1, 1, 2}},
		{2, {5., -2, -2, 2}}
	};
	
	for (const auto& A : cases) {
		Mat     L(A.GetRowCount(), A.GetColCount());
		Mat inv_L(A.GetRowCount(), A.GetColCount());
		Mat inv_A(A.GetRowCount(), A.GetColCount());
		Mat     E(A.GetRowCount(), A.GetColCount());
			
		for (size_t i = 0; i < E.GetRowCount(); ++i) {
			for (size_t j = 0; j < E.GetColCount(); ++j) {
				E(i, j) = i == j ? 1. : 0.;
			}
		}
		
		std::cout << "Testing: " << std::endl << A << std::endl;
		matrix_ops::CholeskyFactor(A, L);
		std::cout << "L:" << std::endl << L << std::endl;
		assert(A == L * TransposeMatView(L));
		for (size_t i = 0; i < L.GetRowCount(); ++i) 
			assert(L(i, i) > 0);
			
		// TODO: add == op
		
		matrix_ops::InverseTriangular(L, inv_L);
		std::cout << "inv_L:" << std::endl << inv_L << std::endl;
		assert(L * inv_L == E);
		
		matrix_ops::CholeskyInverse(A, inv_A);
		std::cout << "inv_A:" << std::endl << inv_A << std::endl;
		assert(A * inv_A == E);
	}
		
	std::cout << "All tests passed" << std::endl;
}
