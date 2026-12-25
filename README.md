# Aeroelastic Modeling of Wings in Proximity (ANSYS + MATLAB + Adams + Fortran)

Viết lại theo quy trình Hình 1 của bài báo Dhital, Nguyen, Han, *Aerosp. Sci. Technol.* 130 (2022) 107955.
Đây không phải code gốc của tác giả. Bản Python nằm ở nhánh `claude/vibrant-meitner-sfmb7t`.

```
ANSYS (wing.mac) --> wing.mnf, nodes.txt --> MATLAB (main.m) --> .cmd --> Adams <--> gfosub.f90 + uvlm.f90
                                                  ^                         |
                                                  +---- tip.txt, wake.txt --+
```

| File | Việc làm |
|---|---|
| `ansys/wing.mac` | Lưới tấm, xuất `nodes.txt` và `wing.mnf` |
| `matlab/parameters.m` | Mọi thông số: tốc độ, khoảng cách, stagger, góc mũi tên... |
| `matlab/pre_process.m` | Lưới khí động, tìm nút gần nhất, ghi `uvlm_input.txt` |
| `matlab/write_cmd.m` | Ghi `structure.cmd`, `aero.cmd`, `run.cmd` |
| `matlab/run_adams.m` | Tạo `uvlm.dll`, chạy Adams |
| `matlab/post_process.m` | Vẽ chuyển vị mũi cánh và vết xoáy |
| `fortran/uvlm.f90` | UVLM, phương trình (7) đến (11) |
| `fortran/gfosub.f90` | Nối Adams với UVLM |
| `test/` | Chạy thử không cần Adams và ANSYS |

Đọc Fortran theo thứ tự: `uvlm_step`, `make_rings`, `vortex_line`, `solve_circulation`,
`compute_forces`, `move_wake`, rồi `gfosub`.

## Chạy thử không cần Adams

Cần MATLAB (hoặc Octave) và gfortran. Trong thư mục gốc:

```matlab
run('test/run_test.m')
```

`fake_adams.f90` đóng vai Adams: giải 6 mode dao động và gọi `gfosub` giống như Adams gọi.
`test/modes.txt` là của cánh không mũi tên, AR 2.5, nên bản thử này chỉ dùng cho `sweep = 0`.
Cánh kép chậm hơn cánh đơn nhiều (vài phút cho 2 giây mô phỏng).

## Chạy với ANSYS và Adams

1. Chạy `ansys/wing.mac` trong ANSYS. Chép `nodes.txt` vào `data/` và `wing.mnf` vào `work/`.
2. Sửa `matlab/parameters.m`. `p.adams` là tên lệnh Adams trên máy. `sweep`, `span`, `chord` phải giống `wing.mac`.
3. Trong thư mục `matlab`, chạy `main`.

## Chưa kiểm tra được

**ANSYS và Adams chưa được chạy**, vì không có hai phần mềm này khi viết code. Cần thử:

- `structure.cmd`: cú pháp tạo cánh đàn hồi từ MNF. Nếu lỗi, tạo cánh bằng tay trong Adams View (Import MNF), đặt tên
  model `wings`, tên cánh `lower` và `upper`, export ra `.cmd` rồi thay nội dung `structure.cmd`. Bài báo cũng làm bằng cách export này.
- `aero.cmd`: tham số `node_id` của lệnh `marker create`, tên các tham số của lệnh GFORCE.
- `run.cmd`: tham số bộ tích phân GSTIFF; các tuỳ chọn dòng lệnh trong `run_adams.m`. Nếu Adams không nhận `.f90`,
  biên dịch hai file thành `.obj` bằng Intel Fortran trước.
- `wing.mac`: gốc cánh nối cứng (CERIG) vào một nút giao diện 10000. Nếu macro ADAMS đòi nhiều nút hơn thì phải thêm nút.
- Cản kết cấu: Adams có thể tự gán cản mặc định cho vật thể đàn hồi. Bài báo không nói, bản thử dùng cản bằng 0.

Cách kiểm tra đầu tiên: so 6 tần số riêng trong Adams với Bảng 3 (1.489, 7.785, 9.294, 24.789, 26.142, 45.865 Hz).

## Đã kiểm tra

Chuyển vị mũi cánh từ Fortran trùng với bản Python (sai khác dưới 1e-6 mm, khi dùng cùng nút kết cấu) cho:
cánh đơn ở 26 và 28.35 m/s, cánh kép ở 25.3 m/s, và cánh kép có stagger 0.5c, góc vểnh 20 độ.

## Khác với bài báo

- Lực đặt tại nút gần tâm panel (`force_position = 0.5`). Bài báo viết "collocation point", ứng với 0.75; giá trị này
  làm tốc độ flutter tăng khoảng 2 m/s và xa kết quả bài báo hơn.
- Nhiễu ban đầu là lực đẩy ngắn ở mũi cánh (`kick`) thay cho chuyển vị mode q1.
- Với lưới 20 x 35 và 8 x 12, một số nút khí động nằm đúng giữa hai nút kết cấu. Chọn nút nào làm tốc độ flutter thay
  đổi trong khoảng 26.4 đến 27.6 m/s (bài báo 25.6). MATLAB ở đây chọn nút phía mép trước, ứng với 27.6 m/s.
- Khối lượng riêng không khí, `core`, `squire` không có trong bài báo.
