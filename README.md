# Aeroelastic Modeling of Wings in Proximity

Code Python viết lại phần tính toán của bài báo K. Dhital, A.T. Nguyen, J.-H. Han,
*Aeroelastic modeling and analysis of wings in proximity*, Aerosp. Sci. Technol. 130 (2022) 107955.
Đây là bản viết lại độc lập, không phải code gốc của tác giả, và không cần ANSYS, MSC Adams hay MATLAB.

## Chạy

```bash
pip install -r requirements.txt
```
```bash
python scripts/flutter_study.py      # Bảng 1 (AGARD), Bảng 3, Hình 12, 13, 16, 17, 21, 23, 24, 26
```
```bash
python scripts/aero_validation.py    # Hình 4, 5, 6
```
```bash
python scripts/time_response.py --speed 25 --gap 0.8 --tip0 -5 5 --name biplane   # kiểu Hình 15, 18, 20, 22, 25, 27
```
```bash
python -m pytest -q tests
```

Kết quả ghi vào `results/`. `--help` của `time_response.py` liệt kê các tham số.

## Cấu trúc

| File | Nội dung | Trong bài báo |
|---|---|---|
| `wingprox/fem.py` | Tấm Mindlin (FSDT), phần tử MITC4, phân tích mode | ANSYS |
| `wingprox/geometry.py` | Góc mũi tên, góc vểnh, khoảng cách, stagger | Hình 10 |
| `wingprox/coupling.py` | Nội suy điểm gần nhất | (1)-(4) |
| `wingprox/uvlm.py` | Biot-Savart, vòng xoáy, áp suất | (6)-(8), (11) |
| `wingprox/timedomain.py` | Vết tự do, lõi xoáy, tích phân thời gian ghép lỏng | (5), (9), (10), Adams |
| `wingprox/linear.py` | UVLM tuyến tính hoá, V-g và trị riêng | thay cho DHM |
| `wingprox/agard.py` | Cánh AGARD 445.6, hiệu chỉnh Prandtl-Glauert | (12), Bảng 1 |

## Chỗ bài báo không cho, và lựa chọn ở đây

| Thiếu hoặc mơ hồ | Lựa chọn | Ảnh hưởng |
|---|---|---|
| Khối lượng riêng không khí | 1.225 kg/m³ | 1.29 làm Uf giảm từ 26.47 xuống 25.87 m/s |
| Cản kết cấu | 0 | tham số `zeta` |
| Điểm đặt lực trên panel (bài chỉ viết "collocation point") | thành phần dừng tại 1/4 panel, dΓ/dt tại tâm vòng xoáy | đặt hết tại collocation: Uf = 28.8 m/s |
| r_c0, a1, ν ở (10) | 0.02c, 1e-4, 1.5e-5 | chỉ bộ giải thời gian |
| Mặt đối xứng ở gốc cánh | không có | có: Uf = 26.51 m/s |
| Hệ số ở (8) | dạng Katz-Plotkin Δp = ρ(V·∇Γ + ∂Γ/∂t) | nếu γ là cường độ xoáy thông thường, (8) như in ra chỉ cho một nửa phần dừng |
| Vật liệu và ordinate cánh AGARD | số liệu công bố rộng rãi, nhập từ trí nhớ; 65A004 lấy từ 65A006 nhân 4/6. **Nên đối chiếu AGARD R-765** | khối lượng 1.719 kg so với 1.699 kg |
| Bề dày, vật liệu của cánh tấm phẳng [35] và cánh delta [36] | **chưa làm** hai cột này của Bảng 1 | |

## So với bài báo

Các đường cong của bài báo được đọc bằng mắt từ hình (khoảng ±0.15 m/s, ±0.1 Hz).

| Đại lượng | Code | Bài báo |
|---|---|---|
| Tần số riêng, Bảng 3 | lệch tối đa 1% | |
| CL sau khởi động đột ngột, AR = 4/8/12/20 | 0.321/0.402/0.436/0.465 | 0.322/0.403/0.437/0.466 |
| Biên độ CL: đơn / cùng pha / ngược pha | 0.43/0.31/0.71 | 0.43/0.32/0.70 |
| Uf, ff cánh đơn AR 2.5 | 26.5 m/s, 4.74 Hz | 25.6 m/s, 5.05 Hz |
| Uf theo khoảng cách, không mũi tên (Hình 17) | cao hơn 4-6% | |
| Uf theo khoảng cách, mũi tên 20° và 45° (Hình 21) | thấp hơn 1-3% | |
| Uf theo góc vểnh (Hình 23) | cao hơn 5-6% | |
| Uf theo stagger (Hình 24, 26) | từ -9.5% đến +6.9% | |
| Chỉ số flutter AGARD | 0.456 | 0.448 (thí nghiệm 0.446) |

Tái hiện được: Uf giảm khi hai cánh gần nhau, dạng flutter ngược pha, Uf cực đại quanh stagger
±0.5c, bước nhảy tần số lên khoảng 5.8 Hz, tính đối xứng của stagger dương và âm.

### Chưa khớp

- **Biên độ LCO.** Ở 28.35 m/s code cho LCO không phụ thuộc nhiễu ban đầu nhưng biên độ khoảng
  260 mm; Hình 14 cho cỡ vài mm. Chưa rõ nguyên nhân. Thử lõi xoáy lớn hơn (0.1c, a1 = 0.01) vẫn
  tăng quá 10 mm và chưa bão hoà. Ở 260 mm, giả thiết kết cấu tuyến tính cũng không còn đúng, nên
  đừng dùng biên độ LCO này để định lượng.
- **Hội tụ lưới (Hình 12).** Uf dao động khoảng ±3% theo lưới, không trơn như trong bài, vì phép nội
  suy điểm gần nhất phụ thuộc cách hai lưới trùng nhau. `transfer="bilinear"` bỏ được hiệu ứng này.
- **Mũi tên 20°, stagger ±0.8c và ±1c**: Uf thấp hơn bài báo khoảng 9%.
- `flutter_study.py` dùng bộ giải tuyến tính, còn Uf của bài báo lấy từ đáp ứng thời gian. Với ghép lỏng,
  hệ tuyến tính cho 26.95 m/s, và mô phỏng thời gian vết tự do tắt dần ở 26.5, tăng dần ở 27.35 m/s.
