# geo-lite

零依赖的 Java GIS 工具库：WGS-84 / CGCS2000 经纬度与大地坐标互转、高斯-克吕格 / UTM 投影、测地线与平面计算。面向高吞吐批处理——热路径零对象分配，纯 `double` 运算，线程安全（所有类型不可变）。

## 特性

- **坐标基准**：WGS-84 与 CGCS2000 椭球（`Ellipsoid`），大地坐标 ↔ 地心地固直角坐标（ECEF）
- **投影**：横轴墨卡托 Krüger 级数至 n⁶（Karney 2011），正反算误差 < 1e-6 m
  - CGCS2000 6° / 3° 带（含与不含带号前缀，EPSG:4491–4554）
  - WGS-84 UTM（EPSG:32601–32760）
  - 按经度自动分带 `zoneNumber(lon, width)`
- **基准转换**：七参数 Helmert（EPSG 1033 position-vector），正逆变换
- **测地线**：Vincenty 正/反算、Haversine 球面近似、航线折线长度
- **平面几何**：距离/方位/偏移、周长、多边形面积（补偿求和）、点到线段距离、射线法点-in-多边形
- **批处理**：`Projection.transform(double[] xy, offset, count, inverse)` 原地批量转换，实测 **正算 590 ns/点（169 万点/秒）、反算 937 ns/点、0 字节分配**

## 快速开始

```java
import dev.geolite.*;

// 1. 经纬度 → CGCS2000 3° 带（EPSG:4547，中央经线 114°E，带号前缀）
Projection p = Projection.epsg(4547);
Grid g = p.forward(new Geo(114.5, 30.2));
// g.east() = 500000 + 带号*1e6 + 东偏移, g.north() = 纬度方向

// 2. 反算回经纬度
Geo back = p.inverse(g);

// 3. 按经度自动选 3° 带（东半球，含前缀）
int zone = Projection.zoneNumber(116.39, 3);           // 39
Projection p39 = Projection.zone(Ellipsoid.CGCS2000, 3, zone, true);

// 4. 批量转换（原地，零分配）
double[] xy = {114.5, 30.2,  116.4, 39.9,  /* ... */};
p.transform(xy, 0, xy.length / 2, false);   // 经纬度 → 平面
p.transform(xy, 0, xy.length / 2, true);    // 平面 → 经纬度

// 5. 大地坐标 ↔ ECEF
Ecef xyz = Ellipsoid.WGS84.toEcef(new Geo(116.39, 39.9, 50.0));
Geo geo  = Ellipsoid.WGS84.fromEcef(xyz);

// 6. WGS-84 ↔ CGCS2000（七参数，单位 m / arcsec / ppm）
Helmert h = new Helmert(dx, dy, dz, rx, ry, rz, ppm);
Geo cgcs = h.transform(wgs84Point, Ellipsoid.WGS84, Ellipsoid.CGCS2000);

// 7. 测地线
Geodesy.Line line = Geodesy.inverse(Ellipsoid.WGS84,
        new Geo(116.39, 39.9), new Geo(121.47, 31.23));
double meters = line.meters(); double azimuth = line.azimuth();  // 方位角，北起顺时针

// 8. 平面几何
double area = Planar.area(p1, p2, p3, p4);
Planar.Position pos = Planar.locate(point, 0.001, ring);
```

## 构建与测试

```bash
mvn -o package        # 离线打包，产出 target/geo-lite-0.1.0.jar
mvn -o test           # 精度回归：1840 组投影 + 240 组测地线对照 PROJ/pyproj
```

参考向量由 `tools/reference.py` 用 pyproj 生成（仅重新生成时需要 pyproj，运行期零依赖）。

## 精度（对照 PROJ，2026-12-31 实测）

| 项目 | 样本 | 最大误差 |
|------|------|----------|
| 投影正算 | 1840 组 / 184 个 EPSG | 7.5e-09 m |
| 投影反算 | 同上 | 1.4e-13 ° |
| ECEF 正反算 | 240 组 | 0 m（XYZ）/ 3.1e-09 m（高程） |
| Vincenty 距离 | 240 组 | 6.6e-05 m |
| Vincenty 方位 | 240 组 | 6.6e-10 ° |

## 性能

`tools/Benchmark.java`（单线程，10 万点 × 10 轮，取中位数）：

```
forward 590.2 ns/point, 1694260 points/s, 0 bytes allocated in 900000 points
inverse 937.0 ns/point, 1067224 points/s, 0 bytes allocated in 900000 points
```

零分配来自：`transform(double[], ...)` 原地读写、正反算复用调用方数组、不产生中间对象。

## 模块一览

| 类 | 职责 |
|----|------|
| `Geo` | 经纬度 + 椭球高，范围校验与经度归一化 |
| `Ecef` | 地心地固直角坐标（米） |
| `Ellipsoid` | WGS84 / CGCS2000 椭球常量与 ECEF 互转 |
| `Projection` | 横轴墨卡托正反算、带号、EPSG 工厂、批量 transform |
| `Grid` | 平面坐标（东/北，米），兼容国内测量习惯 X=北 Y=东 |
| `Planar` | 平面几何：距离、方位、面积、点线关系 |
| `Geodesy` | Vincenty 正反算、Haversine、折线长度 |
| `Helmert` | 七参数基准转换（正逆） |

## 边界与约定

- 投影域限制 ±12°（横轴墨卡托有效范围），越界抛 `IllegalArgumentException`
- `zoneNumber` 只支持东半球（0–180°E）；6° 带 1–30，3° 带 1–60
- Vincenty 近对跖点不收敛时抛 `ArithmeticException`；Haversine 为球面近似，快速但精度约 0.5%
- `Planar` 所有输入必须同一投影坐标系；带号前缀（如 39500000）参与运算，面积计算相对顶点 0 平移以避免大数相消
- `Helmert` 采用 EPSG 1033 position-vector 小角约定，逆变换是旋转矩阵的精确求逆（非符号翻转近似）

## License

MIT
