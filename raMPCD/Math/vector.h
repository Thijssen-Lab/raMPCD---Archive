/*!
    @file vector.h

    @brief Header file for mathematical vector and matrix operations.

    @details
    Generally for operations on individual vectors, rather than views of vectors. As such, these are unparallelised and
    given as KOKKOS_INLINE_FUNCTIONs.
    Matrix related operations are also here, rather than in a seperate file, and are generally prefixed with "mat".
*/

#ifndef VECTOR_H
#define VECTOR_H

#include <Kokkos_Core.hpp>

#include "Math/calc.h"
#include "Utils/types.h"
#include "Utils/defines.h"

/// @brief Container for mathematical operations on individual (mathematical) vectors
namespace Math::Vec {
    /*!
    @brief Adds two vectors of scalars element-wise.

    @tparam dim Compiler-time constant for the dimension of the vectors.
    @param a First vector of scalars.
    @param b Second vector of scalars.
    @param result The sum, a+b
    */
    template <std::size_t dim>
    KOKKOS_INLINE_FUNCTION void add(const scalar (&a)[dim], const scalar (&b)[dim], scalar (&result)[dim]) {
        for (std::size_t i = 0; i < dim; ++i) {
            result[i] = a[i] + b[i];
        }
    }

    /*!
    @brief Scales a vector a by a scalar s

    @tparam dim Compiler-time constant for the dimension of the vectors.
    @param s Scalar value to scale by.
    @param a Vector of scalars.
    @param result The scaled vector, sa
    */
    template <std::size_t dim>
    KOKKOS_INLINE_FUNCTION void scale(const scalar s, const scalar (&a)[dim], scalar (&result)[dim]) {
        for (std::size_t i = 0; i < dim; ++i) {
            result[i] = s * a[i];
        }
    }

    /*!
        @brief Computes the cross product of two 3D vectors, returning the result in a reference parameter.
        @param a First 3D vector.
        @param b Second 3D vector.
        @param result The resulting cross product vector, passed by reference.
    */
    KOKKOS_INLINE_FUNCTION
    void crossprod(const scal3 &a, const scal3 &b, scal3 &result) {
        result[0] = a[1]*b[2] - a[2]*b[1];
        result[1] = a[2]*b[0] - a[0]*b[2];
        result[2] = a[0]*b[1] - a[1]*b[0];
    }

    /*!
        @brief Computes the dot product of two vectors
        @tparam dim Compiler-time constant for the dimension of the vectors.
        @param a Vector of scalars (arbitrary dimension).
        @param b Vector of scalars (arbitrary dimension).
        @return The dot product of the two vectors, a.b = a[0]*b[0] + a[1]*b[1] + ... + a[dim-1]*b[dim-1]
    */
    template <std::size_t dim>
    KOKKOS_INLINE_FUNCTION
    scalar dotprod(const scalar (&a)[dim], const scal (&b)[dim]) {
        scal result = 0.0;
        for (std::size_t i = 0; i < dim; ++i) {
            result += a[i] * b[i];
        }
        return result;
    }

    /*!
        @brief Computes the norm of a given vector
        @tparam dim Compiler-time constant for the dimension of the vectors.
        @param a Vector of scalars (arbitrary dimension).
        @return The norm of the vector, ||a|| = sqrt(a[0]^2 + a[1]^2 + ... + a[dim-1]^2)
    */
    template <std::size_t dim>
    KOKKOS_INLINE_FUNCTION
    scalar norm(const scalar (&a)[dim]) {
        return Kokkos::sqrt(dotprod(a, a));
    }

    /*!
        @brief Normalises a given vector a, returning it as a reference parameter.
        @tparam dim Compiler-time constant for the dimension of the vectors.
        @param a Vector of scalars (arbitrary dimension).
        @param result The normalised vector, a/||a||, passed by reference.
    */
    template <std::size_t dim>
    KOKKOS_INLINE_FUNCTION
    void normalise(const scalar (&a)[dim], scalar (&result)[dim]) {
        scal normValue = norm(a);
        if (normValue == 0.0) {
            // If norm is zero, return a zero vector
            for (std::size_t i = 0; i < dim; ++i) {
                result[i] = 0.0;
            }
        } else {
            for (std::size_t i = 0; i < dim; ++i) {
                result[i] = a[i] / normValue;
            }
        }
    }

    /*!
        @brief Rotates a 3D vector around a given axis by a specified angle, "returning" the result in a reference parameter.
        @param input The input vector to rotate.
        @param axis The axis to rotate around (should be a unit vector).
        @param angle The angle to rotate by (in radians).
        @param result The resulting rotated vector, passed by reference.
    */
    KOKKOS_INLINE_FUNCTION
    void rotate(const scal3 &input, const scal3 &axis, const scal &angle, scal3 &result) {
        // Rodrigues' rotation formula
        // https://en.wikipedia.org/wiki/Rodrigues%27_rotation_formula
        // Note: assuming that axis is passed in normalised!!!

        // precompute things we need
        scal oldLen = Math::Vec::norm(input);  // needed because sometimes the formula changes the length of the vector
        scal3 cProd = {0.0, 0.0, 0.0};
        crossprod(input, axis, cProd);
        scal dotProd = Math::Vec::dotprod(input, axis);  // dot product of input and axis

        // main formula application
        for (int d = 0; d < _3D; ++d) {
            result[d] = input[d] * Kokkos::cos(angle) + cProd[d] * Kokkos::sin(angle) + axis[d] * dotProd * (1.0 - Kokkos::cos(angle));
        }

        // Finally, scale the result to the original length of the input vector
        scal newLen = Math::Vec::norm(result);
        if (Math::Calc::feq(newLen, 0.0)) return;  // if the new length is zero, do nothing (this can happen if input is zero vector)
        for (int d = 0; d < _3D; ++d) {
            result[d] *= oldLen / newLen;
        }
    }

    /*!
        @brief Performs a matrix-vector multiplication for square matrices (A \cdot v)
        @tparam dim Compiler-time constant for the dimension of the square matrix and vector.
        @param A The input square matrix of scalars.
        @param v The input vector of scalars.
        @param result The resulting vector, A \cdot v, passed by reference.
    */
    template <std::size_t dim>
    KOKKOS_INLINE_FUNCTION
    void matMultVec(scal (&A)[dim][dim], scal (&v)[dim], scal (&result)[dim]) {
        for (std::size_t i = 0; i < dim; ++i) {
            result[i] = 0.0;
            for (std::size_t j = 0; j < dim; ++j) {
                result[i] += A[i][j] * v[j];
            }
        }
    }

    /*!
        @brief Computes the determinant of a square matrix of arbitrary dimension.
        @tparam dim Compiler-time constant for the dimension of the square matrix.
        @param mat The input square matrix of scalars.
        @return The determinant of the matrix.
        @note Will only work for dim = 1, 2, or 3.
    */
    template <std::size_t dim>
    KOKKOS_INLINE_FUNCTION
    scal matDet(scal (&mat)[dim][dim]) {
        static_assert(dim <= 3, "Matrix determinant only implemented for dim <= 3");

        if (dim == 1) {
            return mat[0][0];
        } else if (dim == 2) {
            return mat[0][0] * mat[1][1] - mat[0][1] * mat[1][0];
        } else if (dim == 3) {
            scal c1, c2, c3;
            c1 = mat[0][0] * (mat[1][1] * mat[2][2] - mat[1][2] * mat[2][1]);
            c2 = mat[0][1] * (mat[1][0] * mat[2][2] - mat[1][2] * mat[2][0]);
            c3 = mat[0][2] * (mat[1][0] * mat[2][1] - mat[1][1] * mat[2][0]);
            return c1 - c2 + c3;
        }
    }

    /*!
        @brief Inverts a 3x3 matrix, returning the result in a reference parameter.
        @param mat The input 3x3 matrix to invert.
        @param invMat The resulting inverted matrix, passed by reference.
        @note If the matrix is singular (non-invertible), the result will be a zero matrix.
    */
    KOKKOS_INLINE_FUNCTION
    void matInv3(scal (&mat)[3][3], scal (&invMat)[3][3]) {
        scal det = matDet(mat);
        if (Math::Calc::feq(det, 0.0)) {
            // singular matrix and cannot invert. return zero matrix
            for (int dx = 0; dx < _3D; ++dx) for (int dy = 0; dy < _3D; ++dy) {
                invMat[dx][dy] = 0.0;
            }
            return;
        }

        // otherwise, invert using cofactor method
        scal cof[3][3];

        cof[0][0] =  (mat[1][1]*mat[2][2] - mat[1][2]*mat[2][1]);
        cof[0][1] = -(mat[1][0]*mat[2][2] - mat[1][2]*mat[2][0]);
        cof[0][2] =  (mat[1][0]*mat[2][1] - mat[1][1]*mat[2][0]);

        cof[1][0] = -(mat[0][1]*mat[2][2] - mat[0][2]*mat[2][1]);
        cof[1][1] =  (mat[0][0]*mat[2][2] - mat[0][2]*mat[2][0]);
        cof[1][2] = -(mat[0][0]*mat[2][1] - mat[0][1]*mat[2][0]);

        cof[2][0] =  (mat[0][1]*mat[1][2] - mat[0][2]*mat[1][1]);
        cof[2][1] = -(mat[0][0]*mat[1][2] - mat[0][2]*mat[1][0]);
        cof[2][2] =  (mat[0][0]*mat[1][1] - mat[0][1]*mat[1][0]);

        // Adjugate = transpose of cofactor matrix, then divide by det
        scal invDet = 1.0 / det;
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                invMat[i][j] = cof[j][i] * invDet; // transpose here
            }
        }
    }
} // namespace Math::Vec

#endif //VECTOR_H
