using System;
using System.Collections.Generic;
using System.Linq;

namespace RGR_VychMat_WPF.Models
{
    /// <summary>
    /// Математические модели для всех заданий РГР
    /// </summary>
    public class MathModels
    {
        // ===================================================================
        // ЗАДАНИЕ 1: Метод Гаусса, определитель, обратная матрица
        // ===================================================================

        /// <summary>
        /// Вычисление определителя методом Гаусса
        /// </summary>
        public static double DeterminantGauss(double[,] A)
        {
            int n = A.GetLength(0);
            double[,] M = (double[,])A.Clone();
            double det = 1.0;
            int sign = 1;

            for (int i = 0; i < n; i++)
            {
                // Поиск ведущего элемента
                int maxRow = i;
                for (int j = i + 1; j < n; j++)
                {
                    if (Math.Abs(M[j, i]) > Math.Abs(M[maxRow, i]))
                        maxRow = j;
                }

                if (Math.Abs(M[maxRow, i]) < 1e-12)
                    return 0.0;

                // Перестановка строк
                if (maxRow != i)
                {
                    for (int k = i; k < n; k++)
                    {
                        double temp = M[i, k];
                        M[i, k] = M[maxRow, k];
                        M[maxRow, k] = temp;
                    }
                    sign *= -1;
                }

                det *= M[i, i];

                // Исключение
                for (int j = i + 1; j < n; j++)
                {
                    double factor = M[j, i] / M[i, i];
                    for (int k = i; k < n; k++)
                    {
                        M[j, k] -= factor * M[i, k];
                    }
                }
            }

            return sign * det;
        }

        /// <summary>
        /// Решение СЛАУ методом Гаусса
        /// </summary>
        public static double[] SolveGauss(double[,] A, double[] b)
        {
            int n = A.GetLength(0);
            double[,] M = (double[,])A.Clone();
            double[] B = (double[])b.Clone();

            // Прямой ход
            for (int i = 0; i < n; i++)
            {
                // Поиск ведущего элемента
                int maxRow = i;
                for (int j = i + 1; j < n; j++)
                {
                    if (Math.Abs(M[j, i]) > Math.Abs(M[maxRow, i]))
                        maxRow = j;
                }

                if (Math.Abs(M[maxRow, i]) < 1e-12)
                    throw new Exception("Матрица вырождена");

                if (maxRow != i)
                {
                    for (int k = i; k < n; k++)
                    {
                        double temp = M[i, k];
                        M[i, k] = M[maxRow, k];
                        M[maxRow, k] = temp;
                    }
                    double tempB = B[i];
                    B[i] = B[maxRow];
                    B[maxRow] = tempB;
                }

                // Исключение
                for (int j = i + 1; j < n; j++)
                {
                    double factor = M[j, i] / M[i, i];
                    for (int k = i; k < n; k++)
                    {
                        M[j, k] -= factor * M[i, k];
                    }
                    B[j] -= factor * B[i];
                }
            }

            // Обратный ход
            double[] x = new double[n];
            for (int i = n - 1; i >= 0; i--)
            {
                x[i] = B[i];
                for (int j = i + 1; j < n; j++)
                {
                    x[i] -= M[i, j] * x[j];
                }
                x[i] /= M[i, i];
            }

            return x;
        }

        /// <summary>
        /// Обратная матрица методом Гаусса-Жордана
        /// </summary>
        public static double[,] InverseGaussJordan(double[,] A)
        {
            int n = A.GetLength(0);
            double[,] M = (double[,])A.Clone();
            double[,] I = new double[n, n];

            // Создаём единичную матрицу
            for (int i = 0; i < n; i++)
                I[i, i] = 1.0;

            // Прямой ход
            for (int i = 0; i < n; i++)
            {
                // Поиск ведущего элемента
                int maxRow = i;
                for (int j = i + 1; j < n; j++)
                {
                    if (Math.Abs(M[j, i]) > Math.Abs(M[maxRow, i]))
                        maxRow = j;
                }

                if (Math.Abs(M[maxRow, i]) < 1e-12)
                    throw new Exception("Матрица вырождена");

                if (maxRow != i)
                {
                    for (int k = 0; k < n; k++)
                    {
                        double temp = M[i, k];
                        M[i, k] = M[maxRow, k];
                        M[maxRow, k] = temp;

                        temp = I[i, k];
                        I[i, k] = I[maxRow, k];
                        I[maxRow, k] = temp;
                    }
                }

                // Нормировка строки
                double pivot = M[i, i];
                for (int k = 0; k < n; k++)
                {
                    M[i, k] /= pivot;
                    I[i, k] /= pivot;
                }

                // Исключение из других строк
                for (int j = 0; j < n; j++)
                {
                    if (j != i)
                    {
                        double factor = M[j, i];
                        for (int k = 0; k < n; k++)
                        {
                            M[j, k] -= factor * M[i, k];
                            I[j, k] -= factor * I[i, k];
                        }
                    }
                }
            }

            return I;
        }

        // ===================================================================
        // ЗАДАНИЕ 2: Метод квадратных корней (Холецкого)
        // ===================================================================

        /// <summary>
        /// Разложение Холецкого A = L * L^T
        /// </summary>
        public static double[,] CholeskyDecomposition(double[,] A)
        {
            int n = A.GetLength(0);
            double[,] L = new double[n, n];

            for (int i = 0; i < n; i++)
            {
                // Диагональный элемент
                double sumDiag = 0;
                for (int k = 0; k < i; k++)
                    sumDiag += L[i, k] * L[i, k];
                L[i, i] = Math.Sqrt(Math.Max(A[i, i] - sumDiag, 1e-12));

                // Внедиагональные элементы
                for (int j = i + 1; j < n; j++)
                {
                    double sumOff = 0;
                    for (int k = 0; k < i; k++)
                        sumOff += L[j, k] * L[i, k];
                    L[j, i] = (A[j, i] - sumOff) / L[i, i];
                }
            }

            return L;
        }

        /// <summary>
        /// Решение СЛАУ методом Холецкого
        /// </summary>
        public static double[] SolveCholesky(double[,] A, double[] b)
        {
            int n = A.GetLength(0);
            double[,] L = CholeskyDecomposition(A);
            double[] y = new double[n];
            double[] x = new double[n];

            // Прямая подстановка L*y = b
            for (int i = 0; i < n; i++)
            {
                y[i] = b[i];
                for (int j = 0; j < i; j++)
                    y[i] -= L[i, j] * y[j];
                y[i] /= L[i, i];
            }

            // Обратная подстановка L^T*x = y
            for (int i = n - 1; i >= 0; i--)
            {
                x[i] = y[i];
                for (int j = i + 1; j < n; j++)
                    x[i] -= L[j, i] * x[j];
                x[i] /= L[i, i];
            }

            return x;
        }

        // ===================================================================
        // ЗАДАНИЕ 3: Степенной метод
        // ===================================================================

        public class PowerMethodResult
        {
            public double Eigenvalue { get; set; }
            public double[] Eigenvector { get; set; }
            public List<double> HistoryErrors { get; set; }
            public List<double> HistoryEigenvalues { get; set; }
            public int Iterations { get; set; }
        }

        /// <summary>
        /// Степенной метод для поиска максимального собственного числа
        /// </summary>
        public static PowerMethodResult PowerMethod(double[,] A, double tolerance = 1e-10, int maxIter = 100)
        {
            int n = A.GetLength(0);
            double[] v = new double[n];
            for (int i = 0; i < n; i++) v[i] = 1.0;

            // Нормировка
            double norm = Math.Sqrt(v.Sum(x => x * x));
            for (int i = 0; i < n; i++) v[i] /= norm;

            var historyEigenvalues = new List<double>();
            var historyErrors = new List<double>();

            double oldLambda = 0;
            double[] oldV = (double[])v.Clone();

            for (int iter = 0; iter < maxIter; iter++)
            {
                // Умножение матрицы на вектор
                double[] w = new double[n];
                for (int i = 0; i < n; i++)
                {
                    w[i] = 0;
                    for (int j = 0; j < n; j++)
                        w[i] += A[i, j] * v[j];
                }

                // Оценка собственного числа (отношение Рэлея)
                double lambda = 0;
                double dotVV = 0;
                for (int i = 0; i < n; i++)
                {
                    lambda += w[i] * v[i];
                    dotVV += v[i] * v[i];
                }
                lambda /= dotVV;

                historyEigenvalues.Add(lambda);

                // Нормировка
                double normW = Math.Sqrt(w.Sum(x => x * x));
                for (int i = 0; i < n; i++)
                    v[i] = w[i] / normW;

                // Оценка ошибки
                double error = 0;
                for (int i = 0; i < n; i++)
                    error += Math.Abs(v[i] - oldV[i]);
                historyErrors.Add(error);

                if (error < tolerance && Math.Abs(lambda - oldLambda) < tolerance)
                {
                    return new PowerMethodResult
                    {
                        Eigenvalue = lambda,
                        Eigenvector = v,
                        HistoryErrors = historyErrors,
                        HistoryEigenvalues = historyEigenvalues,
                        Iterations = iter + 1
                    };
                }

                oldLambda = lambda;
                for (int i = 0; i < n; i++) oldV[i] = v[i];
            }

            return new PowerMethodResult
            {
                Eigenvalue = oldLambda,
                Eigenvector = v,
                HistoryErrors = historyErrors,
                HistoryEigenvalues = historyEigenvalues,
                Iterations = maxIter
            };
        }

        // ===================================================================
        // ЗАДАНИЕ 4: Нелинейное уравнение x^2 - sin(x) = 0
        // ===================================================================

        public static double F(double x) => x * x - Math.Sin(x);
        public static double DF(double x) => 2 * x - Math.Cos(x);

        /// <summary>
        /// Метод Ньютона
        /// </summary>
        public static (double root, int iterations) NewtonMethod(double x0, double tol = 1e-12, int maxIter = 50)
        {
            double x = x0;
            for (int i = 0; i < maxIter; i++)
            {
                double fx = F(x);
                double dfx = DF(x);
                if (Math.Abs(dfx) < 1e-15) break;

                double xNext = x - fx / dfx;
                if (Math.Abs(xNext - x) < tol)
                    return (xNext, i + 1);
                x = xNext;
            }
            return (x, maxIter);
        }

        /// <summary>
        /// Метод хорд
        /// </summary>
        public static (double root, int iterations) SecantMethod(double a, double b, double tol = 1e-12, int maxIter = 50)
        {
            double fa = F(a);
            double fb = F(b);

            for (int i = 0; i < maxIter; i++)
            {
                if (Math.Abs(fb - fa) < 1e-15) break;
                double x = b - fb * (b - a) / (fb - fa);
                double fx = F(x);

                if (Math.Abs(x - b) < tol)
                    return (x, i + 1);

                a = b; fa = fb;
                b = x; fb = fx;
            }
            return (b, maxIter);
        }

        /// <summary>
        /// Комбинированный метод Ньютона и хорд
        /// </summary>
        public static (double root, int iterations) CombinedMethod(double x0, double tol = 1e-12, int maxIter = 50)
        {
            double xNewton = x0;
            double xChord = x0 - 0.1;

            for (int i = 0; i < maxIter; i++)
            {
                // Шаг Ньютона
                double fx = F(xNewton);
                double dfx = DF(xNewton);
                if (Math.Abs(dfx) > 1e-15)
                    xNewton = xNewton - fx / dfx;

                // Шаг хорд
                if (Math.Abs(F(xChord) - F(xNewton)) > 1e-15)
                {
                    double xChordNew = xChord - F(xChord) * (xChord - xNewton) / (F(xChord) - F(xNewton));
                    xChord = xChordNew;
                }

                double error = Math.Abs(xNewton - xChord);
                if (error < tol)
                    return ((xNewton + xChord) / 2, i + 1);
            }
            return ((xNewton + xChord) / 2, maxIter);
        }

        // ===================================================================
        // ЗАДАНИЕ 5: Интерполяция Лагранжа
        // ===================================================================

        /// <summary>
        /// Многочлен Лагранжа в точке x
        /// </summary>
        public static double LagrangeInterpolation(double[] xPoints, double[] yPoints, double x)
        {
            double result = 0;
            int n = xPoints.Length;

            for (int i = 0; i < n; i++)
            {
                double term = yPoints[i];
                for (int j = 0; j < n; j++)
                {
                    if (j != i)
                        term *= (x - xPoints[j]) / (xPoints[i] - xPoints[j]);
                }
                result += term;
            }

            return result;
        }

        /// <summary>
        /// Генерация точек для построения графика интерполяции
        /// </summary>
        public static (List<double> x, List<double> yTrue, List<double> yLagrange)
            GenerateInterpolationPoints(double[] xPoints, double[] yPoints, double xStart, double xEnd, int count = 200)
        {
            var xs = new List<double>();
            var yTrue = new List<double>();
            var yLagrange = new List<double>();

            double step = (xEnd - xStart) / (count - 1);
            for (int i = 0; i < count; i++)
            {
                double x = xStart + i * step;
                xs.Add(x);
                yTrue.Add(Math.Pow(x, 1.0 / 3.0));
                yLagrange.Add(LagrangeInterpolation(xPoints, yPoints, x));
            }

            return (xs, yTrue, yLagrange);
        }
    }
}