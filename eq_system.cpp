#include <iostream>
#include <cmath>
#include <cstring>

void matrix_copy(double** A, double** B, int n){
    for(int i = 0; i < n; ++i){
        for(int j = 0; j < n; ++j){
            A[i][j] = B[i][j];
        }
    }
}

void del_matrix(double** A){
    delete[] A[0];
    delete[] A;
    A = nullptr;
}

double** new_matrix(int n, int m, int byte = 0){
    double** A = new double*[n];
    A[0] = new double[n*m];
    for(int i = 1; i < n; ++i){
        A[i] = A[i-1] + m;
    }
    for(int i = 0; i < n; ++i){
        for(int j = 0; j < m; ++j){
            if(byte!=0){
                std::cin >> A[i][j];
            }
            else{
                A[i][j] = byte;
            }
        }
    }
    return A;
}

void LUP_dec(double** A, double** L, double** U, int* pi, int n){
    for(int i = 0; i < n; ++i){
        pi[i] = i;
    }
    int k1 = 0;
    for(int k = 0; k < n; ++k){
        U[k][k] = A[k][k];
        double max = 0.0;
        for(int i = k; i < n; ++i){
            if((std::abs(A[i][k])) > max){
                max = (std::abs(A[i][k]));
                k1 = i;
            }
        }
        std::swap(pi[k], pi[k1]);
        for(int i = 0; i < n; ++i){
            std::swap(A[k][i], A[k1][i]);
            std::swap(L[k][i], L[k1][i]);
            for(int p = k; p < n; ++p){
                L[p][k] = A[p][k]/U[k][k];
                U[k][p] = A[k][p];
            }
        }
        for(int i = k; i < n; ++i){
            for(int j = k; j < n; ++j){
                A[i][j] = A[i][j] - L[i][k]*U[k][j];
            }
        }
    }
}

double* LUP_solve(double** L, double** U, int* p, double* b, int n){
    double* x = new double [n];
    double* y = new double [n];
    std::memset(y, 0, sizeof(double)*n);
    std::memset(x, 0, sizeof(double)*n);
    for(int i = 0; i < n; ++i){
        double sum = 0;
        for(int j = 0; j < i; ++j){
            sum += L[i][j] * y[j];
        }
        y[i] = b[p[i]] - sum;
    }
    for(int i = n-1; i >= 0; --i){
        double sum = 0;
        for(int j = n-1; j > i; --j){
            sum += U[i][j]*x[j];
        }
        x[i] = (y[i] - sum)/U[i][i];
    }
    delete [] y;
    y = nullptr;
    return x;
}

int main(){
    int n = 0;
    std::cin >> n;
    double** TMP = new_matrix(n,n+1,1);
    double** A = nullptr;
    double** L = nullptr;
    double** U = nullptr;
    A = new_matrix(n,n);
    L = new_matrix(n,n);
    U = new_matrix(n,n);
    matrix_copy(A, TMP, n);
    int* pi = new int[n];
    double* b = new double[n];
    for(int i = 0; i < n; ++i){
        b[i] = TMP[i][n];
    }
    LUP_dec(A,L,U,pi,n);
    double* solve = LUP_solve(L,U,pi,b,n);
    for(int i = 0; i < n; ++i){
        std::cout << solve[i] << " ";
    }
    del_matrix(TMP);
    del_matrix(A);
    del_matrix(L);
    del_matrix(U);
    delete[] pi;
    delete[] solve;
    delete[] b;
    return 0;
}
