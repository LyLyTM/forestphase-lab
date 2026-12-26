# forestphase-lab

Phòng thí nghiệm exact quy mô nhỏ về **căn chỉnh pha theo rừng (Forest Phase Alignment) cho CQF 3 hàng đợi diện rộng**, dựa trên bài báo *Beyond Acyclic Dependencies: Forest Phase Alignment for Wide-Area 3-Queue Cyclic Queuing and Forwarding* (Ling, Cheng, Zhan, Liu & Wang; arXiv:2612.40188, nộp 24/12/2026, https://arxiv.org/abs/2612.40188). Lab chỉ đọc abstract nên **không tái lập mô hình delay/chứng minh gốc**; mô hình dưới đây do lab tự hình thức hoá từ các khẳng định trong abstract, mọi số liệu là tính toán exact của lab (`Fraction`/số nguyên scale, thư viện chuẩn Python thuần), đối chiếu oracle brute-force.

## Mô hình

- Mỗi phụ thuộc port là cạnh có hướng `u -> v` với **lệch pha** `g ∈ [0,1)` (đơn vị slot) và trọng số `w > 0` (số flow). Chọn **offset** `x_v ∈ [0,1)` cho mỗi port, delay dư của cạnh là `d_e(x) = frac(g_e + x_u − x_v) ∈ [0,1)`; cạnh **được căn chỉnh** khi `d_e = 0`, tức `x_v = x_u + g_e (mod 1)`.
- Quanh mọi chu trình có hướng, tổng delay đồng dư với **phần dư** `R = frac(Σ g_e)` modulo 1: offset chỉ phân phối lại phần dư, không xoá được (đúng khẳng định trung tâm của abstract). Mục tiêu: cực tiểu tổng delay dư có trọng số `Σ w_e d_e`.
- **EPA** (kiểu bài báo, bản lab): duyệt cạnh theo thứ tự đến, căn chỉnh cạnh nếu tập đã căn chỉnh vẫn không chu trình (Kruskal theo thứ tự đến). **FPA** (bản lab): local search hoán đổi một cạnh trên các spanning forest, bắt đầu từ rừng EPA (nên không bao giờ tệ hơn EPA) hoặc nhiều khởi đầu ngẫu nhiên. **Tối ưu exact**: liệt kê mọi spanning forest (backtracking + union-find), căn chỉnh từng rừng; oracle độc lập là brute-force mọi offset trên lưới `1/q`.

## Cách chạy

```bash
python3 -m unittest discover -s tests   # 18 test, ~5 giây
python3 -m benchmarks.bench             # 10 bảng, ~34 giây
```

## Phát hiện chính

- **Nghiệm tối ưu căn chỉnh một spanning forest — kiểm chứng exact trên census.** Mọi gán lệch pha trên lưới: tam giác (128 instance), vuông+đường chéo (486), K4 (1.458), tam giác hai chiều (729) — tổng 2.801 instance, chi phí rừng tốt nhất **bằng exact** tối ưu brute-force trên mọi offset lưới, 0 sai lệch. Đây là dạng kiểm chứng hữu hạn của khẳng định "có nghiệm tối ưu căn chỉnh spanning forest" trong abstract, trong mô hình của lab.
- **Vòng (ring) có công thức đóng: tối ưu = `w_min · R`.** Đặt toàn bộ phần dư lên cạnh nhẹ nhất là tối ưu vì tổng delay quanh vòng `≥ R`; rải phần dư không bao giờ tốt hơn. Hệ quả: EPA theo thứ tự đến để phần dư rơi vào cạnh cuối bất kể trọng số — vòng chế tạo trọng số `(1,2,3,4,100)`, `R = 2/3`: tối ưu `2/3`, EPA `200/3`, **gấp đúng 100 lần**. Trên 200 vòng ngẫu nhiên (trọng số 1–9), tỉ lệ EPA/tối ưu trung vị 3,0, p90 8,0. Độ lệch trọng số là nguyên nhân: trọng số đều thì EPA = tối ưu luôn; trọng số trong `[1,81]` thì trung vị 5,0, p90 29,5, max 78.
- **Local search một hoán đổi từ rừng EPA hụt tối ưu thường xuyên; đa khởi đầu cứu gần hết.** Đồ thị regular n=6 bậc 3 (hai chiều): hụt 29/60, khoảng tương đối tối đa 36,1%; K6 hụt 20/40 (tối đa 52,1%); K7 hụt 16/25. Thêm 8 khởi đầu rừng ngẫu nhiên: còn hụt 2/60, 1/40, 3/25 với khoảng tối đa ≤ 14,1%. Tức trong mô hình này, "chọn rừng bằng local search" nhạy với điểm khởi đầu hơn nhiều so với bản thân bước hoán đổi — khởi đầu EPA là khởi đầu tệ một cách hệ thống (nó đã cam kết theo thứ tự đến).
- **Thứ tự đến của EPA tự nó gây dao động lớn.** Cùng một instance regular n=6, 30 thứ tự đến ngẫu nhiên: EPA/tối ưu trung bình min 1,10, trung vị 1,71, max 2,36 (tệ nhất 3,24). Thứ tự tốt nhất gần tối ưu nhưng EPA không có cơ chế chọn thứ tự.
- **Phụ thuộc càng dày, delay dư trung bình càng cao và khoảng EPA–FPA càng rộng.** Circulant n=12 hai chiều, delay dư trung bình (slot): bậc 2 EPA 0,262 → FPA-local 0,186; bậc 8 EPA 0,416 → FPA-local 0,279 (không căn chỉnh: ~0,46; rừng trọng số cực đại MST nằm giữa: 0,196–0,371). Căn chỉnh một rừng chỉ xoá được `n−1` cạnh; phần cạnh còn lại mang phần dư của mọi chu trình độc lập.
- **Vòng có flow: khoảng EPA–tối ưu co lại khi vòng lớn.** Vòng n port, flow chọn cung ngẫu nhiên cộng trọng số từng hop: n=20/100 flow EPA/tối ưu 1,19; n=50/500 flow 1,07; n=100/1.000 flow 1,05, delay dư trung bình tối ưu 0,0050 slot so 0,495 khi không căn chỉnh. (Chuẩn hoá của lab khác bài báo nên không so trực tiếp phần trăm 1,9–4,0% so CQF đồng bộ thời gian mà tác giả báo; hướng co lại thì khớp định tính.)
- **Độ chính xác offset là ngân sách thật.** Lệch pha trên lưới 1/60, vòng n=5: giới hạn offset trên lưới 1/2, 1/3, 1/4, 1/6, 1/12 tốn thêm trung bình 2,54 / 1,90 / 1,21 / 0,87 / 0,33 chi phí; lưới 1/60 tốn thêm đúng 0 vì offset căn chỉnh rừng nằm sẵn trên lưới lệch pha. Đồng hồ chỉ cần chính xác tới lưới lệch pha là đủ — mịn hơn không lợi gì trong mô hình này.
- **Phần dư không hiếm khi bằng 0 nhưng kỳ vọng không nhỏ.** Census vòng lệch pha đều trên lưới 1/q: `P(R=0) = 1/q`, `E[R] = (q−1)/(2q)` (0,375 tại q=4, 0,417 tại q=6) — phần dư điển hình gần nửa slot, nên việc đặt nó lên cạnh nào (trọng số) quan trọng hơn việc "giảm" nó, vì giảm là không thể.
- **Liệt kê exact nổ nhanh, local search rẻ.** Số spanning forest: K8 262.144 (Cayley `n^(n−2)`), regular n=10 bậc 3 hai chiều 761.856; trong khi local search dùng trung bình 87–138 lần đánh giá rừng. Đây là phía thực dụng của tính NP-complete mà abstract khẳng định cho dữ liệu hữu tỉ.

## Giới hạn

- Chỉ đọc abstract: định nghĩa delay/EPA/FPA gốc, điều kiện dữ liệu nguyên cho khẳng định FPA ≤ EPA, và cách chuẩn hoá phần trăm của bài báo chưa được đối chiếu toàn văn; EPA/FPA ở đây là bản tự hình thức hoá của lab (EPA = Kruskal theo thứ tự đến, FPA = local search hoán đổi một cạnh).
- Census oracle lưới chỉ chứng minh tính tối ưu của rừng trên các instance hữu hạn đã liệt kê (lệch pha trên lưới, đồ thị nhỏ), không phải chứng minh tổng quát.
- Phụ thuộc hai chiều được mô hình hoá thành hai cạnh có hướng độc lập; flow thật có thể ràng buộc hai chiều chặt hơn.

## English summary

Exact small-scale laboratory for Forest Phase Alignment in wide-area 3-queue CQF (Ling–Cheng–Zhan–Liu–Wang, arXiv:2612.40188; abstract only, the paper's exact delay model and proofs are not reproduced). The lab formalises dependencies as directed edges with phase gap `g ∈ [0,1)` and weight `w`, port offsets `x`, excess delay `frac(g + x_u − x_v)`; around any directed cycle the delays sum to a number congruent to the residual `R = frac(Σg)` mod 1. EPA is Kruskal-by-arrival-order, FPA is single-swap local search over spanning forests, and the exact optimum enumerates all spanning forests, cross-checked against a brute-force offset-grid oracle. Findings: on a census of 2,801 small instances the best forest-aligned cost equals the grid optimum exactly, every time; a ring has closed-form optimum `w_min·R`, while arrival-order EPA can be exactly 100× optimal on a constructed weighted ring (median 3× on random rings, driven purely by weight skew — equal weights make EPA optimal); single-swap local search from the EPA forest misses the optimum in 29/60, 20/40 and 16/25 instances (regular n=6, K6, K7; worst relative gap 52%), but 8 random restarts cut misses to 2/60, 1/40, 3/25; EPA's arrival order alone swings its ratio between mean-min 1.10 and mean-max 2.36 on identical instances; on circulant dependencies (n=12, both directions) mean excess delay grows with degree (EPA 0.262→0.416 slots from degree 2 to 8) with FPA-local consistently below EPA (0.186→0.279); on flow-weighted rings the EPA/optimum ratio shrinks from 1.19 (n=20, 100 flows) to 1.05 (n=100, 1000 flows); offset quantisation is a real budget (mean extra cost 2.54 on a 1/2 grid down to exactly 0 once the offset grid matches the gap grid); the cycle residual satisfies `P(R=0)=1/q`, `E[R]=(q−1)/(2q)` on a 1/q gap grid; exact forest enumeration explodes (K8: 262,144 forests; regular n=10: 761,856) while local search needs only ~87–138 evaluations. Standard library only; 18 tests, 10 benchmark tables.

## Giấy phép

MIT.
