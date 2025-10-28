#include <iostream>
#include <cmath>
#include <iomanip>

double** new_matrix_4(int n, int m, int byte = 0){
    double** A = new double*[n*sizeof(double*)+n*m*sizeof(double)];
    if(A == nullptr){
        return nullptr;
    }
    A[0] = (double*)(A + n);
    for(int i = 1; i < n; ++i){
        A[i] = A[i - 1] + m;
    }
    for(int i = 0; i < n; ++i){
        for(int j = 0; j < m; ++j){
            if(byte != 0){
                std::cin>>A[i][j];
            }
            else{
                A[i][j] = (double)byte;
            }
        }
    }
    return A;
}

double** new_matrix(int n, int m, int byte = 0){
    double** A = new double*[n];
    for(int i = 0; i < n; ++i){
        A[i] = new double[m];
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

double** transponce(double** A, int n, int m){
    double** C = new_matrix(m,n);
    for(int i = 0; i < n; ++i){
        for(int j = 0; j < m; ++j){
            C[j][i] = A[i][j];
        }
    }
    return C;
}

double det(double** A, int n, int m, double coef){
    double ans = A[0][0];
    for(int i = 1; i < n; ++i){
        for(int j = 0; j < m; ++j){
            if(i == j){
                ans *= A[i][j];
            }
        }
    }
    return ans*coef;
}

int get_rang(double** A, int n, int m){
    double eps = 1e-12;
    int rang = 0;
    for(int i = 0; i < n; ++i){
        for(int j = 0; j < m; ++j){
            if((i == j)&&(std::abs(A[i][j]) > eps)){
                rang++;
                break;
            }
        }
    }
    return rang;
}

double** matrix_copy(double** A, int n, int m){
    double** B = new_matrix(n,m);
    for(int i = 0; i < n; ++i){
        for(int j = 0; j < m; ++j){
            B[i][j] = A[i][j];
        }
    }
    return B;
}

void show(double** A, int n, int m){ // демонстрация матрицы
    for(int i = 0; i < n; ++i){
        for(int j = 0; j < m; ++j){
            std::cout<<std::fixed<<std::setw(8)<<std::setprecision(6)<< A[i][j]<<" ";
        }
        std::cout<<"\n";
    }
    std::cout<<"\n";
}

void del_matrix(double** A, int n){
    for(int i = 0; i < n; ++i){
        delete[] A[i];
    }
    delete[] A;
    A = nullptr;
}

void gaussian_elimination(double** A, int n, int m, double& coef){
    double eps = 1e-12; // машинная точность
    for(int k = 0; k < n; ++k){
        double maxx = 0.0;
        int index = 0;
        for(int i = k; i < n; ++i){ // ищем максимум по модулю в столбце
            if(std::abs(A[i][k]) > maxx){
                maxx = std::abs(A[i][k]);
                index = i; // индекс максимума
            }
        }
        if(std::abs(maxx) < eps){
            continue; // если у нас в столбце одни нули то пропускаем его шоб не делить на 0
        }
        if(k != index){
            std::swap(A[k], A[index]);
            coef*= -1.0;
            std::cout<<"switch "<<k<<"\n";
        }
        show(A,n,m);
        maxx = A[k][k]; // прикол чтобы мы не делили на абсолютное значение максимума иначе мы не получим строго 1 в нужном столбце
        std::cout<<maxx<<"\n";
        for(int i = k; i < m; ++i){
            A[k][i] = A[k][i] / maxx; //
        }
        std::cout<<"sep "<<k<<"\n";
        show(A,n,m);
        for(int j = k; j < n-1; ++j){
            double tmp = A[j+1][k];
            for(int i = k; i < m; ++i){
                A[j+1][i] = A[j+1][i] + (A[k][i] * (-1.0*tmp));
                coef *= (A[k][i]*(-1.0*tmp));
            }
        }
        std::cout<<"sub "<<k<<"\n";
        show(A,n,m);
    }
}

int main(){
    int n,m = 0;
    double coef = 1.0;
    std::cin >> n >> m;
    if(m == 0){
        m = n + 1;
    }
    double** A = new_matrix_4(n, m, 1);
    if(n < m){
        double** B = transponce(A,n,m);
        gaussian_elimination(B,m,n,coef);
        std::cout<<"rang = "<<get_rang(B,m,n)<<" "<<"d = "<<det(B,m,n,coef);
        delete[] B;
    }
    else{
        gaussian_elimination(A,n,m,coef);
        std::cout<<"rang = "<<get_rang(A,n,m)<<" "<<"det = "<<det(A,n,m,coef);
    }
    delete[] A;
    return 0;
}
