# geo-lite

Java 17+ 的轻量 GIS 工具库，运行时只依赖 `java.base`。提供 WGS-84 / CGCS2000 大地坐标与 ECEF 互转、高斯-克吕格 / UTM 投影、七参数基准转换、测地线与平面计算。使用 `double` 运算，可复用同一投影或转换实例，批量计算使用调用方提供的数组。

## 特性

- **坐标基准**：WGS-84 与 CGCS2000 椭球（`Ellipsoid`），大地坐标 ↔ 地心地固直角坐标（ECEF）
- **投影**：横轴墨卡托 Krüger 级数至 n⁶（Karney 2011），复用椭球系数，采用 Clenshaw 递推
  - CGCS2000 6° / 3° 带（含与不含带号前缀，EPSG:4491–4554）
  - WGS-84 UTM（北半球 EPSG:32601–32660，南半球 EPSG:32701–32760）
  - 按经度自动分带 `zoneNumber(lon, width)`
- **基准转换**：七参数 Helmert（EPSG 1033 position-vector），正逆变换
- **测地线**：Vincenty 正/反算、Haversine 球面近似、航线折线长度
- **平面几何**：距离、方位、偏移、周长、多边形面积（补偿求和）、点到线段距离和点与多边形的位置关系
- **批处理**：投影、ECEF、七参数均可原地转换。轨迹长度、周长、面积与点面判定也能直接读取坐标数组

## 快速开始

```java
import dev.geolite.*;

// 1. EPSG:4547，CGCS2000 3° 带，中央经线 114°E，无带号前缀
Projection p = Projection.epsg(4547);
Grid g = p.forward(new Geo(114.5, 30.2));
// 东坐标约 548146.414 m，北坐标约 3342389.899 m
// 中央经线上 EPSG:4547 的东坐标是 500000 m，带号前缀版 EPSG:4526 则是 38500000 m

// 2. 反算回经纬度
Geo back = p.inverse(g);

// 3. 按经度自动选 3° 带（东半球，含前缀）
int zone = Projection.zoneNumber(116.39, 3);           // 39
Projection p39 = Projection.zone(Ellipsoid.CGCS2000, 3, zone, true);

// 4. 二维原地转换，复用同一投影
double[] xy = {114.5, 30.2, 113.8, 39.9};
p.transform(xy, 0, xy.length / 2, false);   // 经纬度 → 平面
p.transform(xy, 0, xy.length / 2, true);    // 平面 → 经纬度

// 5. 大地坐标 ↔ ECEF，三元组分别为经纬高和 XYZ
double[] xyz = {116.39, 39.9, 50, 121.47, 31.23, 8};
Ellipsoid.WGS84.toEcef(xyz, 0, 2);
Ellipsoid.WGS84.fromEcef(xyz, 0, 2);

// 6. 示例参数仅供演示。实际转换使用对应参考框架和历元的测定参数
Helmert h = new Helmert(1, 2, -3, 0.1, -0.3, 0.6, 1.2);
h.transform(xyz, 0, 2, Ellipsoid.WGS84, Ellipsoid.CGCS2000);
h.reverse(xyz, 0, 2, Ellipsoid.WGS84, Ellipsoid.CGCS2000); // 椭球顺序不变

// 7. 测地线
Geodesy.Line line = Geodesy.inverse(Ellipsoid.WGS84,
        new Geo(116.39, 39.9), new Geo(121.47, 31.23));
double meters = line.meters(); double azimuth = line.azimuth();  // 方位角，北起顺时针

// 8. 从数组计算轨迹长度和投影平面几何，不改动输入
double route = Geodesy.length(Ellipsoid.CGCS2000, xy, 0, 2);
double[] ring = {0,0, 3,0, 3,4, 0,4};
double area = Planar.area(ring, 0, 4);              // 12 m²
double perimeter = Planar.perimeter(ring, 0, 4);   // 14 m
Planar.Position pos = Planar.locate(1, 1, 0.001, ring, 0, 4); // INSIDE
```

## 原地转换与分块

`offset` 是首个坐标在数组中的元素下标，`count` 是点数。平面坐标先东后北，地理坐标先经后纬。角度用十进制度，长度和椭球高用米。二维投影忽略高程，反算得到的 `Geo` 高程为 0。

| 场景 | 正向 / 反向 | 每点元素数 |
|---|---|---:|
| 经纬度 ↔ 东、北坐标 | `p.transform` 的最后一个参数，正算传 `false`，反算传 `true` | 2 |
| 经纬高 ↔ 地心地固 XYZ | `el.toEcef` / `el.fromEcef` | 3 |
| 在 XYZ 上应用七参数 | `h.apply` / `h.undo` | 3 |
| 经纬高跨基准转换 | `h.transform` / `h.reverse`，都传入源椭球、目标椭球 | 3 |

对连续输入，按 4,096 点复用一个数组，最后一块传实际点数。二维数组有效载荷为 64 KiB，三维为 96 KiB。多个线程可共享同一计算实例，各自写入独立数组或互不重叠的范围。库内部不创建线程池。

范围错误会在写入前抛出 `IndexOutOfBoundsException`。坐标错误会保留已完成的前缀，失败点和后续数据维持原值。例如，异常消息中的 `point 1` 指当前批次的第二点。修正该点后，二维转换从 `offset + 2` 继续，三维从 `offset + 3` 继续，剩余点数均为 `count - 1`。需要逐点恢复时，直接使用 `h.transform` 或 `h.reverse`，它们在中间步骤失败时也保留原始三元组。

## 构建与测试

```bash
mvn package           # 首次构建准备插件和测试依赖，产出 target/geo-lite-0.2.0-SNAPSHOT.jar
mvn -o test           # 本地依赖齐全后可离线复测
```

参考向量由 `tools/reference.py` 用 pyproj 生成（仅重新生成时需要 pyproj，运行期零依赖）。

## 精度（对照 PROJ，2026-12-31 实测）

| 项目 | 样本 | 最大误差 |
|------|------|----------|
| 投影正算 | 1840 组 / 184 个 EPSG | 7.5e-09 m |
| 投影反算 | 同上 | 1.4e-13 ° |
| 投影域边界、带号及跨日界线 | 140 组 | 4.2e-09 m / 1.8e-11 ° |
| ECEF 正反算 | 240 组 | 0 m（XYZ）/ 2.6e-09 m（高程） |
| Vincenty 距离 | 240 组 | 6.6e-05 m |
| Vincenty 方位 | 240 组 | 6.6e-10 ° |

## 性能

Windows 11 x64，i9-13900HX，单线程，固定 32 MiB 堆。采用 `Benchmark projection` 的历史数据集，用相同驱动交替运行原版和开发版。每版 5 个独立 JVM，每次预热 12 轮、测量 9 轮，每轮 10 万点。下表为各进程耗时中位数的中位数，不含复制输入和校验结果。

| JDK | 方向 | 0.1.0（ns/点） | 0.2.0-SNAPSHOT（ns/点） | 耗时降低 |
|---|---|---:|---:|---:|
| OpenJDK 17.0.2 | 正算 | 216.31 | 72.47 | 66.5% |
| OpenJDK 17.0.2 | 反算 | 373.05 | 103.25 | 72.3% |
| Oracle JDK 25.0.4.1 | 正算 | 129.94 | 51.71 | 60.2% |
| Oracle JDK 25.0.4.1 | 反算 | 205.58 | 82.08 | 60.1% |

**分配口径**　两个 JDK 均在 16 MiB 堆中完成投影、ECEF 和七参数各 1,000 万点往返。复用缓冲区，预热后调用线程计数器记录 0 B，计时段无 GC。构造实例、保留返回对象、可变参数临时数组及异常均可能分配内存。

**进程内存**　16 MiB 是 Java 堆上限。上述六次独立运行中，Windows 进程峰值工作集为 42.2–52.4 MiB，包含 JVM 本身。缓冲区只需一块，处理更多点时保持同样的块大小。

**包体**　使用 Java 17 构建的核心 JAR 为 22,050 字节。默认保留源文件名和行号，调试时可用 `mvn -Dmaven.compiler.debuglevel=source,lines,vars clean package` 加回局部变量信息。

构建后在项目根目录执行以下命令。Windows 下类路径使用分号，在 macOS/Linux 上将类路径分隔符换成冒号。

```bash
javac --release 17 -encoding UTF-8 -cp target/classes -d target/bench tools/Benchmark.java tools/StreamCheck.java
java -Xms32m -Xmx32m -Draw=true -cp "target/bench;target/classes" Benchmark projection
java -Xms32m -Xmx32m -cp "target/bench;target/classes" Benchmark matrix
java -Xms32m -Xmx32m -cp "target/bench;target/classes" Benchmark objects
java -Xms32m -Xmx32m -cp "target/bench;target/classes" Benchmark cartesian
java -Xms32m -Xmx32m -cp "target/bench;target/classes" Benchmark paths
java -Xms16m -Xmx16m -cp "target/bench;target/classes" StreamCheck projection
java -Xms16m -Xmx16m -cp "target/bench;target/classes" StreamCheck ecef
java -Xms16m -Xmx16m -cp "target/bench;target/classes" StreamCheck helmert
```

`matrix` 覆盖带内、投影域边缘和南北半球 UTM，每批 1、256、4096 或 100000 点。`objects` 比较新建与复用投影实例。`cartesian` 对比三次遍历和逐点完成的转换，并校验两者结果一致。`paths` 的耗时按输入顶点数计算。`StreamCheck` 将生成、正反算及校验都纳入测量，可在模式后指定点数。当前 JVM 不提供分配计数时显示 `n/a`。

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
- `zoneNumber` 仅支持东半球。6° 带 1–30，3° 带 1–60，3° 带在 0° ≤ 经度 < 1.5° 时没有正带号，抛 `IllegalArgumentException`
- Vincenty 近对跖点可能不收敛，抛 `ArithmeticException`。重合点方位角为 `NaN`，极短线的方位角对坐标舍入敏感。需要球面近似时显式调用 `haversine`
- `Planar` 的输入必须在同一投影坐标系中。带号前缀（如 39500000）参与运算，面积计算相对顶点 0 平移以避免大数相消。环可省略重复的尾点，`locate` 的容差单位为米
- `Helmert` 采用 EPSG 1033 position-vector 小角约定。构造参数依次是三轴平移（米）、三轴旋转（角秒）、尺度改正（ppm）。逆变换对线性化矩阵精确求逆

## License

MIT
