# Домашнее задание 5 — Предсказание и парное выравнивание третичных структур белка

**Студент:** Бунь Павел Андреевич, группа 23216

## 1. Исходные данные (вариант №41)

- **Аминокислотная последовательность (100 а.о.):**
  ```
  MIPLLLAALLCVPAGALTCYGDSGQPVDWFVVYKLPALRGSGEAAQRGLQYKYLDESSGGWRDGRALINSPEGAVGRSLQPLYRSNTSQLAFLLYNDQPP
  ```
  *(сохранена в [sequence.fasta](sequence.fasta))*
- **Предсказатель 1:** **ESMFold** (`ColabFold/ESMFold.ipynb`)
- **Предсказатель 2:** **RoseTTAFold2** (`ColabFold/RoseTTAFold2.ipynb`)
- **Программа парного выравнивания:** **jFATCAT-rigid** (веб-сервис [RCSB PDB Pairwise Structure Alignment](https://www.rcsb.org/alignment), везде указана `Chain A`)
- **Визуализация:** [RCSB PDB 3D-View (Mol*)](https://www.rcsb.org/3d-view/) и **PyMOL** (раскраска по цепям: оранжевый — ESMFold, синий — RoseTTAFold2)

---

## 2. Результаты предсказания структур

| Инструмент | Параметры | Метрики качества | Выходной PDB |
|---|---|---|---|
| **ESMFold** | `num_recycles=3`, `copies=1` | `pTM = 0.603`, `pLDDT = 72.557` | `esmfold/esmfold_pred_de2ad/ptm0.603_r3_default.pdb` |
| **RoseTTAFold2** | `num_recycles=6`, `msa=mmseqs2` (`N=2048`) | `pLDDT = 0.782` (`78.2`), `PAE = 9.484` | `rosettafold2/rosettafold2_pred_X1_de2ad/rf2_seed0_00_pred.pdb` |

---

## 3. Результаты парного выравнивания (jFATCAT-rigid)

Выравнивание выполнено на `https://www.rcsb.org/alignment` методом **jFATCAT (rigid)** для `Chain A` обеих структур:

| Структура | Цепь | RMSD (Å) | TM-score | Sequence Identity | Aligned Residues | Длина |
|---|---|---|---|---|---|---|
| `esmfold_pred.pdb` | `A` | — | — | — | — | 100 |
| `rosettafold2_pred.pdb` | `A` | **3.05** | **0.66** | **94%** | **92** | 100 |

- Выровненные структуры: `alignment/aligned_structures.pdb` (Chain A — ESMFold, Chain B — RoseTTAFold2), а также исходные mmCIF-файлы из RCSB (`alignment/esmfold_pred.pdb.A.cif`, `alignment/rosettafold2_pred.pdb.A.cif`).
- Выравнивание последовательностей: `alignment/sequence_alignment.fasta`.
- Матрица трансформации и метрики: `alignment/transformation_matrices.json`, `alignment/alignment_metrics.json`.

---

## 4. Структура репозитория

- `sequence.fasta` — исходная первичная последовательность
- `notebooks/ESMFold.ipynb`, `notebooks/RoseTTAFold2.ipynb` — ноутбуки Google Colab с параметрами и результатами запуска
- `esmfold/` — предсказание ESMFold (PDB, PAE-матрица, графики уверенности)
- `rosettafold2/` — предсказание RoseTTAFold2 (PDB, MSA, настройки запуска, `.npz`)
- `alignment/` — полная выдача jFATCAT-rigid (выровненные структуры в mmCIF и PDB, FASTA-выравнивание, JSON-матрица трансформации и метрики)
- `visualization/alignment.pse`, `visualization/visualize.pml` — сессия PyMOL и скрипт визуализации
- `screenshots/` — снимки экрана с раскрашенным по цепям выравниванием (RCSB Mol* и PyMOL)

---

## 5. Выводы о совпадении полученных предсказаний

1. **Глобальная укладка (TM-score = 0.66):** значение `TM-score > 0.5` говорит о том, что **ESMFold** и **RoseTTAFold2** независимо предсказали одну и ту же общую топологию (фолд) белка. Обе модели формируют одинаковое компактное глобулярное ядро из β-слоёв и α-спиралей.
2. **Причина повышенного RMSD (3.05 Å на 92 остатках):** основное расхождение сосредоточено на неструктурированном N-концевом участке (примерно первые 15–18 остатков, вероятно сигнальный пептид или гибкий «хвост») и на C-концевом участке. Из-за разной ориентации этих гибких концевых участков жёсткое выравнивание (`jFATCAT-rigid`) даёт `RMSD = 3.05 Å`, несмотря на очень близкое совпадение структурированного ядра.
3. **Уверенность моделей:** `RoseTTAFold2` с опорой на множественное выравнивание последовательностей (`MSA N=2048`) показал чуть более высокую среднюю уверенность (`pLDDT ≈ 78.2`) по сравнению с однопоследовательностным `ESMFold` (`pLDDT ≈ 72.6`, `pTM = 0.603`), что ожидаемо для белков с достаточным числом гомологов в базах данных.
4. **Итог:** предсказания хорошо согласуются в структурированной области домена и подтверждают надёжность полученной 3D-модели ядра белка.
