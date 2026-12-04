# Bohl Re=8 窄板

运行算例：

- `../test_3d_bohl_flat_plate_re8_glass_relax`
- `../test_3d_bohl_flat_plate_re8_rigid`（STL 从 relax 的 `data/` 拷贝，不另存一份）

文献点：`reference/fig3_re8_reference.csv`（68 点，Fig. 3 左列 Re=8）。读图说明见 `reference/FIG3_DATA_README_zh.md`。`fig3_re8_digitized.png` 只画实验点。

保留档的四相位误差写在 `docs/ophelie/tests/Mechanical stirring/Bohl/velocity_validation/README_zh.md`。最接近的是 dualray k1、φ=0.258，相对 L2 21.0%（16/17）。运行产物不入库。

对照脚本：`tools/compare_fig3_points.py`、`tools/compare_fig3_profiles.py`。
