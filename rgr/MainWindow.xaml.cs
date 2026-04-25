using System;
using System.Collections.Generic;
using System.Linq;
using System.Windows;
using OxyPlot;
using OxyPlot.Axes;
using OxyPlot.Series;
using RGR_VychMat_WPF.Models;

namespace RGR_VychMat_WPF
{
    public partial class MainWindow : Window
    {
        public MainWindow()
        {
            InitializeComponent();
        }

        // ========== ЗАДАНИЕ 1 ==========
        private void BtnTask1_Click(object sender, RoutedEventArgs e)
        {
            try
            {
                double[,] A = { { 3, 2, 1 }, { 3, 1, 4 }, { 2, -1, 4 } };
                double[] b = { 6, 8, 5 };

                // Определитель
                double det = MathModels.DeterminantGauss(A);

                // Решение СЛАУ
                double[] x = MathModels.SolveGauss(A, b);

                // Обратная матрица
                double[,] invA = MathModels.InverseGaussJordan(A);

                string result = $"═══════════════════════════════════════════════════════════\n";
                result += $"ЗАДАНИЕ 1: Метод Гаусса\n";
                result += $"═══════════════════════════════════════════════════════════\n\n";
                result += $"Определитель det(A) = {det:F6}\n";
                result += $"Проверка (np.linalg.det = 11.0): {(Math.Abs(det - 11.0) < 1e-6 ? "✓" : "✗")}\n\n";
                result += $"Решение СЛАУ Ax = b:\n";
                result += $"  x₁ = {x[0]:F6}\n";
                result += $"  x₂ = {x[1]:F6}\n";
                result += $"  x₃ = {x[2]:F6}\n\n";
                result += $"Проверка A*x:\n";
                double[] check = new double[3];
                for (int i = 0; i < 3; i++)
                {
                    check[i] = 0;
                    for (int j = 0; j < 3; j++)
                        check[i] += A[i, j] * x[j];
                    result += $"  [{check[i]:F1}] ≈ [{b[i]}]  {(Math.Abs(check[i] - b[i]) < 1e-6 ? "✓" : "✗")}\n";
                }

                result += $"\nОбратная матрица A⁻¹:\n";
                for (int i = 0; i < 3; i++)
                    result += $"  [{invA[i, 0]:F4}, {invA[i, 1]:F4}, {invA[i, 2]:F4}]\n";

                result += $"\nПроверка A * A⁻¹ ≈ I:\n";
                for (int i = 0; i < 3; i++)
                {
                    result += $"  [";
                    for (int j = 0; j < 3; j++)
                    {
                        double sum = 0;
                        for (int k = 0; k < 3; k++)
                            sum += A[i, k] * invA[k, j];
                        result += $"{sum:F4} ";
                    }
                    result += $"]\n";
                }

                TxtTask1Result.Text = result;
            }
            catch (Exception ex)
            {
                TxtTask1Result.Text = $"Ошибка: {ex.Message}";
            }
        }

        // ========== ЗАДАНИЕ 2 ==========
        private void BtnTask2_Click(object sender, RoutedEventArgs e)
        {
            try
            {
                double[,] A = { { 3.1, 1.5, 1.0 }, { 1.5, 2.5, 0.5 }, { 1.0, 0.5, 4.2 } };
                double[] b = { 10.83, 9.20, 17.10 };

                double[] x = MathModels.SolveCholesky(A, b);

                string result = $"═══════════════════════════════════════════════════════════\n";
                result += $"ЗАДАНИЕ 2: Метод квадратных корней (Холецкого)\n";
                result += $"═══════════════════════════════════════════════════════════\n\n";
                result += $"Решение СЛАУ:\n";
                result += $"  x₁ = {x[0]:F6}\n";
                result += $"  x₂ = {x[1]:F6}\n";
                result += $"  x₃ = {x[2]:F6}\n\n";

                // Проверка
                result += $"Проверка A*x:\n";
                for (int i = 0; i < 3; i++)
                {
                    double check = 0;
                    for (int j = 0; j < 3; j++)
                        check += A[i, j] * x[j];
                    result += $"  [{check:F4}] ≈ [{b[i]}]  разница = {Math.Abs(check - b[i]):F4}\n";
                }

                // Разложение Холецкого
                double[,] L = MathModels.CholeskyDecomposition(A);
                result += $"\nРазложение Холецкого L (нижнетреугольная):\n";
                for (int i = 0; i < 3; i++)
                    result += $"  [{L[i, 0]:F4}, {L[i, 1]:F4}, {L[i, 2]:F4}]\n";

                TxtTask2Result.Text = result;
            }
            catch (Exception ex)
            {
                TxtTask2Result.Text = $"Ошибка: {ex.Message}\nУбедитесь, что матрица симметрична и положительно определена.";
            }
        }

        // ========== ЗАДАНИЕ 3 ==========
        private void BtnTask3_Click(object sender, RoutedEventArgs e)
        {
            try
            {
                double[,] A = { { 1, 2, 3 }, { 0, 3, 5 }, { 0, 0, 6 } };

                var result = MathModels.PowerMethod(A, 1e-10, 50);

                // Аналитические значения
                double lambdaAnalytical = 6.0;
                double[] vAnalytical = { 19.0 / 15.0, 5.0 / 3.0, 1.0 };
                double norm = Math.Sqrt(vAnalytical.Sum(x => x * x));
                for (int i = 0; i < 3; i++) vAnalytical[i] /= norm;

                string text = $"═══════════════════════════════════════════════════════════\n";
                text += $"ЗАДАНИЕ 3: Степенной метод\n";
                text += $"═══════════════════════════════════════════════════════════\n\n";
                text += $"Матрица A = [[1, 2, 3], [0, 3, 5], [0, 0, 6]]\n\n";
                text += $"Результат степенного метода:\n";
                text += $"  λ_max = {result.Eigenvalue:F10}\n";
                text += $"  Аналитическое λ_max = {lambdaAnalytical:F10}\n";
                text += $"  Погрешность = {Math.Abs(result.Eigenvalue - lambdaAnalytical):F2e}\n";
                text += $"  Итераций = {result.Iterations}\n\n";
                text += $"Собственный вектор:\n";
                text += $"  v₁ = {result.Eigenvector[0]:F6}\n";
                text += $"  v₂ = {result.Eigenvector[1]:F6}\n";
                text += $"  v₃ = {result.Eigenvector[2]:F6}\n\n";
                text += $"Аналитический вектор (нормированный):\n";
                text += $"  v₁ = {vAnalytical[0]:F6}\n";
                text += $"  v₂ = {vAnalytical[1]:F6}\n";
                text += $"  v₃ = {vAnalytical[2]:F6}\n";
                text += $"  Расхождение = {Math.Abs(result.Eigenvector[2] - vAnalytical[2]):F2e}\n\n";
                text += $"Теоретическая скорость сходимости: |λ₂/λ₁| = 3/6 = 0.5\n";
                text += $"Фактическое затухание ошибки за последнюю итерацию: ";
                if (result.HistoryErrors.Count >= 2)
                {
                    double ratio = result.HistoryErrors[result.HistoryErrors.Count - 1] /
                                   result.HistoryErrors[result.HistoryErrors.Count - 2];
                    text += $"{ratio:F4}\n";
                }

                TxtTask3Result.Text = text;

                // Построение графика
                var plotModel = new PlotModel { Title = "Сходимость степенного метода" };
                plotModel.Axes.Add(new LogarithmicAxis
                {
                    Position = AxisPosition.Left,
                    Title = "Погрешность |λ - λ*|",
                    Base = 10
                });
                plotModel.Axes.Add(new LinearAxis
                {
                    Position = AxisPosition.Bottom,
                    Title = "Номер итерации"
                });

                var series = new LineSeries
                {
                    Title = "Погрешность",
                    MarkerType = MarkerType.Circle,
                    LineStyle = LineStyle.Solid,
                    StrokeThickness = 1.5
                };

                for (int i = 0; i < result.HistoryEigenvalues.Count; i++)
                {
                    double error = Math.Abs(result.HistoryEigenvalues[i] - lambdaAnalytical);
                    if (error > 1e-16)
                        series.Points.Add(new DataPoint(i + 1, error));
                }

                plotModel.Series.Add(series);
                PlotPowerMethod.Model = plotModel;
            }
            catch (Exception ex)
            {
                TxtTask3Result.Text = $"Ошибка: {ex.Message}";
            }
        }

        // ========== ЗАДАНИЕ 4 ==========
        private void BtnTask4_Click(object sender, RoutedEventArgs e)
        {
            try
            {
                // Поиск корней
                var root1 = MathModels.NewtonMethod(1.0, 1e-12, 50);
                var root2 = MathModels.SecantMethod(0.8, 1.0, 1e-12, 50);
                var rootCombined = MathModels.CombinedMethod(1.0, 1e-12, 50);

                string text = $"═══════════════════════════════════════════════════════════\n";
                text += $"ЗАДАНИЕ 4: Комбинированный метод Ньютона и хорд\n";
                text += $"Уравнение: f(x) = x² - sin(x) = 0\n";
                text += $"═══════════════════════════════════════════════════════════\n\n";
                text += $"Корни уравнения:\n";
                text += $"  • x₁ = 0 (точный корень)\n";
                text += $"  • x₂ ≈ 0.8767262154\n\n";
                text += $"Сравнение методов для корня x₂:\n";
                text += $"  Метод Ньютона:      корень = {root1.root:F12}, итераций = {root1.iterations}\n";
                text += $"  Метод хорд:         корень = {root2.root:F12}, итераций = {root2.iterations}\n";
                text += $"  Комбинированный:    корень = {rootCombined.root:F12}, итераций = {rootCombined.iterations}\n\n";
                text += $"Проверка f(x₂) = {MathModels.F(rootCombined.root):F2e}\n";

                TxtTask4Result.Text = text;

                // Построение графика функции
                var plotModel = new PlotModel { Title = "Функция f(x) = x² - sin(x)" };
                plotModel.Axes.Add(new LinearAxis { Position = AxisPosition.Left, Title = "f(x)" });
                plotModel.Axes.Add(new LinearAxis { Position = AxisPosition.Bottom, Title = "x" });

                var functionSeries = new LineSeries { Title = "f(x)", Color = OxyColors.Blue, StrokeThickness = 2 };
                var zeroSeries = new LineSeries { Title = "y = 0", Color = OxyColors.Red, StrokeThickness = 1, LineStyle = LineStyle.Dash };

                for (double x = -0.5; x <= 2.0; x += 0.01)
                {
                    functionSeries.Points.Add(new DataPoint(x, MathModels.F(x)));
                }
                zeroSeries.Points.Add(new DataPoint(-0.5, 0));
                zeroSeries.Points.Add(new DataPoint(2.0, 0));

                // Отметка корней
                var rootPoints = new ScatterSeries { Title = "Корни", MarkerType = MarkerType.Circle, MarkerFill = OxyColors.Green, MarkerSize = 8 };
                rootPoints.Points.Add(new ScatterPoint(0, 0));
                rootPoints.Points.Add(new ScatterPoint(rootCombined.root, 0));

                plotModel.Series.Add(functionSeries);
                plotModel.Series.Add(zeroSeries);
                plotModel.Series.Add(rootPoints);

                PlotFunction.Model = plotModel;
            }
            catch (Exception ex)
            {
                TxtTask4Result.Text = $"Ошибка: {ex.Message}";
            }
        }

        // ========== ЗАДАНИЕ 5 ==========
        private void BtnTask5_Click(object sender, RoutedEventArgs e)
        {
            try
            {
                double[] xPoints = { 1.0, 1.1, 1.3, 1.5 };
                double[] yPoints = { 1.0, 1.032, 1.091, 1.145 };
                double xTarget = 1.15;

                double yLagrange = MathModels.LagrangeInterpolation(xPoints, yPoints, xTarget);
                double yTrue = Math.Pow(xTarget, 1.0 / 3.0);

                string text = $"═══════════════════════════════════════════════════════════\n";
                text += $"ЗАДАНИЕ 5: Интерполяционный многочлен Лагранжа\n";
                text += $"Функция: y = x^(1/3)\n";
                text += $"═══════════════════════════════════════════════════════════\n\n";
                text += $"Таблица значений:\n";
                text += $"  x:   1.0    1.1    1.3    1.5\n";
                text += $"  y:   1.000  1.032  1.091  1.145\n\n";
                text += $"Результат интерполяции в x = {xTarget}:\n";
                text += $"  y(1.15) ≈ {yLagrange:F6}\n";
                text += $"  Точное значение: {yTrue:F6}\n";
                text += $"  Абсолютная погрешность: {Math.Abs(yLagrange - yTrue):F2e}\n";
                text += $"  Относительная погрешность: {Math.Abs(yLagrange - yTrue) / Math.Abs(yTrue) * 100:F4}%\n\n";
                text += $"Проверка в узлах интерполяции:\n";
                for (int i = 0; i < xPoints.Length; i++)
                {
                    double check = MathModels.LagrangeInterpolation(xPoints, yPoints, xPoints[i]);
                    text += $"  x = {xPoints[i]:F1}: точное = {yPoints[i]:F6}, интерполированное = {check:F6}, разница = {Math.Abs(yPoints[i] - check):F2e}\n";
                }

                TxtTask5Result.Text = text;

                // Построение графика
                var plotModel = new PlotModel { Title = "Интерполяция Лагранжа: y = x^(1/3)" };
                plotModel.Axes.Add(new LinearAxis { Position = AxisPosition.Left, Title = "y" });
                plotModel.Axes.Add(new LinearAxis { Position = AxisPosition.Bottom, Title = "x" });

                var (xs, yTruePlot, yLagrangePlot) = MathModels.GenerateInterpolationPoints(xPoints, yPoints, 0.95, 1.55, 200);

                var trueSeries = new LineSeries { Title = "Точная функция y = x^(1/3)", Color = OxyColors.Blue, StrokeThickness = 2 };
                var lagrangeSeries = new LineSeries { Title = "Многочлен Лагранжа", Color = OxyColors.Red, StrokeThickness = 2, LineStyle = LineStyle.Dash };
                var pointsSeries = new ScatterSeries { Title = "Узлы интерполяции", MarkerType = MarkerType.Circle, MarkerFill = OxyColors.Black, MarkerSize = 6 };

                for (int i = 0; i < xs.Count; i++)
                {
                    trueSeries.Points.Add(new DataPoint(xs[i], yTruePlot[i]));
                    lagrangeSeries.Points.Add(new DataPoint(xs[i], yLagrangePlot[i]));
                }

                for (int i = 0; i < xPoints.Length; i++)
                    pointsSeries.Points.Add(new ScatterPoint(xPoints[i], yPoints[i]));

                plotModel.Series.Add(trueSeries);
                plotModel.Series.Add(lagrangeSeries);
                plotModel.Series.Add(pointsSeries);

                PlotLagrange.Model = plotModel;
            }
            catch (Exception ex)
            {
                TxtTask5Result.Text = $"Ошибка: {ex.Message}";
            }
        }
    }
}