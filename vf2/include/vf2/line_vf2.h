#include <ros/ros.h>
#include <iostream>
#include <vector>
#include <cmath>
#include <algorithm>
#include <unordered_set>
#include <unordered_map>
#include <Eigen/Dense>          // Eigen核心矩阵库
#include <Eigen/SVD>            // 奇异值分解(SVD)
#include <Eigen/Geometry>   
using namespace std;

const double EPSILON = 1e-6;
const double ANGLE_THRESHOLD = 50.0 * M_PI / 180.0; // 5度的角度误差阈值

////节点比较参数
const double IOU_THRESHOLD = 0.7;
const double MATCH_LENGTH_THRESHOLD = 1;
const double NODE_ANGLE_THRESHOLD = 30.0 * M_PI/180.0;

////边比较参数
const double A_ = 0.3,  B_ = 0.2 ;
const double EDGE_ANGLE_THRESHOLD = 30.0 * M_PI/180.0;

////合并类参数
const double MERGE_distance_threshold = 0.2;
const double MERGE_anlge_threshold = 20.0 * M_PI/180.0;

//////////////////////////// 三维几何点定义 ////////////////////////////
struct Point3D {
    double x, y, z;
    Point3D(double x=0, double y=0, double z=0) : x(x), y(y), z(z) {}
    
    double norm() const {
        return sqrt(x*x + y*y + z*z);
    }
    
    double getXYAngle() const {
        double angle = atan2(y, x);
        if (angle < 0) angle += 2 * M_PI;
        return angle;
    }

    Point3D operator-(const Point3D& other) const {
        return {x-other.x, y-other.y, z-other.z};
    }

        // 重载负号运算符，用于反向向量
    Point3D operator-() const {
        return {-x, -y, -z};
    }
    bool operator==(const Point3D& other) const {
        return std::abs(x-other.x)<0.01 && std::abs(y-other.y)<0.01 && std::abs(z-other.z)<0.01;
    }
};


Point3D normalize(const Point3D& v) {
    double n = v.norm();
    if(n < EPSILON) return v;
    return {v.x/n, v.y/n, v.z/n};
}

double dot(const Point3D& a, const Point3D& b) {
    return a.x*b.x + a.y*b.y + a.z*b.z;
}

Point3D cross(const Point3D& a, const Point3D& b) {
    return {
        a.y*b.z - a.z*b.y,
        a.z*b.x - a.x*b.z,
        a.x*b.y - a.y*b.x
    };
}

//////////////////////////// 线段类定义 ////////////////////////////
class LineSegment {
public:
    Point3D start;
    Point3D end;
    Point3D direction;
    double length;
    int type;
    int id;
    int unmerged_count;  // 新增：连续未合并次数
    int in_keyframenum;
    bool need_extern;

    LineSegment(const Point3D& s, const Point3D& e, int t=0) 
        : start(s), end(e), type(t), unmerged_count(0) {
        direction = normalize(end - start);  ///归一化
        length = (end - start).norm();
        id = 0;
        in_keyframenum = -1;
        need_extern = false;
    }
    
    // 计算与另一直线的距离范围[min, max]
    std::pair<double, double> distanceToLineSegment(const LineSegment& other) const {
        std::vector<double> dists = {
            (start - other.start).norm(),
            (start - other.end).norm(),
            (end - other.start).norm(),
            (end - other.end).norm()
        };
        auto [min_it, max_it] = std::minmax_element(dists.begin(), dists.end());
        return {*min_it, *max_it};
    }

    // 计算与点的距离范围[min, max]
    std::pair<double, double> distanceToPoint(const Point3D& p) const {
        double d1 = (start - p).norm();
        double d2 = (end - p).norm();
        return {std::min(d1, d2), std::max(d1, d2)};
    }

        // 计算点到线段所在直线的距离
    double LinedistanceToPoint(const Point3D& point) const {
        // 计算从线段起点到目标点的向量
        Point3D pointVec = point - start;
        
        // 计算方向向量的叉积
        Point3D crossProd = cross(pointVec, direction);
        
        // 距离 = 叉积的模 / 方向向量的模
        // 由于direction是单位向量，可以简化为叉积的模
        return crossProd.norm();
    }

    double distanceToLineSegment_frommid(const LineSegment& other) const {
        // 计算从线段起点到目标点的向量
        Point3D mid1 , mid2;
        mid1.x = (start.x + end.x)/2;
        mid1.y = (start.y + end.y)/2;
        mid1.z = (start.z + end.z)/2;
        mid2.x = (other.start.x + other.end.x)/2;
        mid2.y = (other.start.y + other.end.y)/2;
        mid2.z = (other.start.z + other.end.z)/2;
        return (mid1-mid2).norm();
    }

    double maxDistanceToLine(const LineSegment& other) const {
        // 计算当前线段两个端点到另一线段所在直线的距离
        double dist_start = other.LinedistanceToPoint(this->start);
        double dist_end = other.LinedistanceToPoint(this->end);
        
        // 返回最大值
        return std::max(dist_start, dist_end);
    }

    double midDistanceToLine(const LineSegment& other) const {
        // 计算当前线段两个端点到另一线段所在直线的距离
        Point3D mid1 ;
        mid1.x = (start.x + end.x)/2;
        mid1.y = (start.y + end.y)/2;
        mid1.z = (start.z + end.z)/2;
        double dist_mid = other.LinedistanceToPoint(mid1);
        // 返回最大值
        return dist_mid;
    }

    double projectionOverlapLength(const LineSegment& other) const {
        // 1. 获取当前线段的方向轴（单位向量）
        const Point3D& axis = this->direction;

        // 2. 将当前线段的两个端点投影到自身方向轴上
        double this_proj_start = dot(this->start, axis);
        double this_proj_end   = dot(this->end, axis);
        auto [this_min, this_max] = std::minmax({this_proj_start, this_proj_end});

        // 3. 将另一线段的两个端点投影到当前线段的方向轴上
        double other_proj_start = dot(other.start, axis);
        double other_proj_end   = dot(other.end, axis);
        auto [other_min, other_max] = std::minmax({other_proj_start, other_proj_end});

        // 4. 计算投影区间的重叠部分
        double overlap_start = std::max(this_min, other_min);
        double overlap_end   = std::min(this_max, other_max);

        // 5. 返回重叠长度（若无重叠则返回0）
        return std::max(0.0, overlap_end - overlap_start);
    }

    // 计算方向向量夹角（返回弧度，范围0~π/2）
    double angleWith(const LineSegment& other) const {
        // 确保方向向量已归一化
        Point3D dir1 = normalize(direction);
        Point3D dir2 = normalize(other.direction);
        // 计算点积
        double cos_theta = dot(dir1, dir2);
        // 数值安全处理
        if(cos_theta > 1.0) cos_theta = 1.0;  // 处理浮点误差
        else if(cos_theta < -1.0) cos_theta = -1.0;
        // 计算夹角（取绝对值使结果在0~90度之间）
        // std::cout<<std::acos(fabs(cos_theta))<<std::endl;
        return std::acos(fabs(cos_theta));
    }

};

  // 比较函数，用于角度排序

    // 标准化角度集合，使其最小角度为0
    vector<double> normalizeAngles(const vector<Point3D>& points) {
        if (points.empty()) return {};
        
        vector<double> angles;
        for (const auto& seg : points) {
            angles.push_back(seg.getXYAngle());
        }
        sort(angles.begin(), angles.end());
        
        // 找到最小角度
        double minAngle = angles[0];
        
        // 标准化所有角度
        for (auto& angle : angles) {
            angle -= minAngle;
            if (angle < 0) angle += 2 * M_PI;
        }
        
        // 重新排序（因为可能有角度环绕）
        sort(angles.begin(), angles.end());
        
        return angles;
    }

    // 检查两个角度差是否在允许误差范围内匹配
    bool angleDiffMatch(double diff1, double diff2) {
        // 处理角度环绕情况
        double diff = fabs(diff1 - diff2);
        diff = min(diff, 2 * M_PI - diff); // 取较小的一侧
        return diff <= ANGLE_THRESHOLD;
    }

    // 检查两个刺球图是否可以通过xy平面旋转相互转换（考虑角度误差）
    bool canRotateToMatch(const vector<Point3D>& graph1, const vector<Point3D>& graph2,vector<double>& diffs1, vector<double> & diffs2 ) {
        if (graph1.size() != graph2.size()) return false;
        
        // 标准化两个图形的角度（忽略z坐标）
        auto angles1 = normalizeAngles(graph1);
        auto angles2 = normalizeAngles(graph2);
        
        // 计算角度差序列
        for (size_t i = 1; i < angles1.size(); ++i) {
            diffs1.push_back(angles1[i] - angles1[i-1]);
        }
        // 添加最后一个角度差（环绕）
        diffs1.push_back(2 * M_PI - angles1.back() + angles1[0]);
        
        for (size_t i = 1; i < angles2.size(); ++i) {
            diffs2.push_back(angles2[i] - angles2[i-1]);
        }
        diffs2.push_back(2 * M_PI - angles2.back() + angles2[0]);
        
        // 检查两个角度差序列是否在误差范围内匹配（允许循环移位）
        if (diffs1.size() != diffs2.size()) return false;
        
        // 尝试所有可能的循环移位
        for (size_t offset = 0; offset < diffs2.size(); ++offset) {
            bool match = true;
            for (size_t i = 0; i < diffs1.size(); ++i) {
                size_t j = (offset + i) % diffs2.size();
                if (!angleDiffMatch(diffs1[i], diffs2[j])) {
                    match = false;
                    break;
                }
            }
            if (match) return true;
        }
        
        return false;
    }

Point3D calculateMid_point(LineSegment seg) {
    Point3D p;
    p.x = (seg.start.x + seg.end.x) / 2;
    p.y = (seg.start.y + seg.end.y) / 2;
    p.z = (seg.start.z + seg.end.z) / 2;
    return p;
}
//////////////////////////// 图结构定义 ////////////////////////////
struct GraphNode {
    int id;
    LineSegment segment;
    
    GraphNode(int id, const LineSegment& seg) 
        : id(id), segment(seg) {}
};

struct GraphEdge {
    int from, to;
    double min_dist;
    double max_dist;
    double angle;
    
    GraphEdge(int f, int t, double dmin, double dmax, double a)
        : from(f), to(t), min_dist(dmin), max_dist(dmax), angle(a) {}
};

class LineGraph {
public:
    std::vector<GraphNode> nodes;
    std::vector<GraphEdge> edges;
    std::unordered_map<int, std::vector<int>> adjacency;

    void addNode(int id, const LineSegment& seg) {
        nodes.emplace_back(id, seg);
    }

    void addEdge(int from, int to) {
        const auto& seg1 = nodes[from].segment;
        const auto& seg2 = nodes[to].segment;
        
        auto [dmin, dmax] = seg1.distanceToLineSegment(seg2);
        double angle = seg1.angleWith(seg2);
        
        edges.emplace_back(from, to, dmin, dmax, angle);
        adjacency[from].push_back(to);
        adjacency[to].push_back(from);
    }
    
    // 新增：删除节点函数
    bool deleteNode(int node_id) {
        // 1. 验证节点是否存在
        if (node_id < 0 || node_id >= nodes.size()) {
            return false;
        }

        // 2. 收集所有需要删除的边
        std::vector<size_t> edges_to_remove;
        for (size_t i = 0; i < edges.size(); ++i) {
            if (edges[i].from == node_id || edges[i].to == node_id) {
                edges_to_remove.push_back(i);
            }
        }

        // 3. 倒序删除边（避免索引错乱）
        std::sort(edges_to_remove.rbegin(), edges_to_remove.rend());
        for (auto idx : edges_to_remove) {
            edges.erase(edges.begin() + idx);
        }

        // 4. 更新邻接表
        adjacency.erase(node_id); // 删除该节点的邻接关系
        for (auto& [id, neighbors] : adjacency) {
            neighbors.erase(
                std::remove(neighbors.begin(), neighbors.end(), node_id),
                neighbors.end()
            );
        }

        // 5. 删除节点（标记为无效而非物理删除，保持索引稳定）
        nodes[node_id].segment.type = -1; // 标记为无效节点

        return true;
    }

    // 清除所有节点和边
    void clear() {
        nodes.clear();
        edges.clear();
        adjacency.clear();
    }
};

// 计算两组匹配线段之间的相对位姿，返回4x4变换矩阵
Eigen::Matrix4d calculateRelativeTransform(const LineGraph& pattern, 
                                         const LineGraph& target,
                                         const std::unordered_map<int, int>& matches) {
    Eigen::Matrix4d transform = Eigen::Matrix4d::Identity();
    
    if (matches.empty()) {
        return transform;
    }

    // 收集所有匹配线段的中点和方向
    std::vector<Point3D> pattern_points;
    std::vector<Point3D> target_points;
    std::vector<Point3D> pattern_directions;
    std::vector<Point3D> target_directions;

    for (const auto& [p_id, t_id] : matches) {
        const auto& p_seg = pattern.nodes[p_id].segment;
        const auto& t_seg = target.nodes[t_id].segment;
        
        pattern_points.push_back(calculateMid_point(p_seg));
        target_points.push_back(calculateMid_point(t_seg));
        pattern_directions.push_back(p_seg.direction);
        target_directions.push_back(t_seg.direction);
    }

    // 计算质心
    Point3D pattern_center, target_center;
    for (size_t i = 0; i < pattern_points.size(); ++i) {
        pattern_center.x += pattern_points[i].x;
        pattern_center.y += pattern_points[i].y;
        pattern_center.z += pattern_points[i].z;
        
        target_center.x += target_points[i].x;
        target_center.y += target_points[i].y;
        target_center.z += target_points[i].z;
    }
    
    double inv_size = 1.0 / pattern_points.size();
    pattern_center.x *= inv_size;
    pattern_center.y *= inv_size;
    pattern_center.z *= inv_size;
    target_center.x *= inv_size;
    target_center.y *= inv_size;
    target_center.z *= inv_size;

    // 计算平移
    Eigen::Vector3d translation;
    translation.x() = target_center.x - pattern_center.x;
    translation.y() = target_center.y - pattern_center.y;
    translation.z() = target_center.z - pattern_center.z;

    // 构建协方差矩阵 (使用中点+方向)
    Eigen::Matrix3d H = Eigen::Matrix3d::Zero();
    for (size_t i = 0; i < pattern_points.size(); ++i) {
        // 中点贡献
        Eigen::Vector3d p(pattern_points[i].x - pattern_center.x,
                          pattern_points[i].y - pattern_center.y,
                          pattern_points[i].z - pattern_center.z);
        Eigen::Vector3d t(target_points[i].x - target_center.x,
                          target_points[i].y - target_center.y,
                          target_points[i].z - target_center.z);
        H += p * t.transpose();
        
        // 方向向量贡献 (权重可调)
        Eigen::Vector3d p_dir(pattern_directions[i].x,
                              pattern_directions[i].y,
                              pattern_directions[i].z);
        Eigen::Vector3d t_dir(target_directions[i].x,
                              target_directions[i].y,
                              target_directions[i].z);
        H += 0.5 * p_dir * t_dir.transpose(); // 方向向量权重设为0.5
    }

    // SVD分解求旋转
    Eigen::JacobiSVD<Eigen::Matrix3d> svd(H, Eigen::ComputeFullU | Eigen::ComputeFullV);
    Eigen::Matrix3d U = svd.matrixU();
    Eigen::Matrix3d V = svd.matrixV();

    // 计算旋转矩阵
    Eigen::Matrix3d R = V * U.transpose();
    
    // 处理反射情况
    if (R.determinant() < 0) {
        V.col(2) *= -1;
        R = V * U.transpose();
    }

    // 构建4x4变换矩阵
    transform.block<3,3>(0,0) = R;
    transform.block<3,1>(0,3) = translation;
    std::cout << "\nEstimated 4x4 Transformation Matrix:" << std::endl;
    std::cout << "┌                                             ┐" << std::endl;
    for (int i = 0; i < 4; ++i) {
        std::cout << "| ";
        for (int j = 0; j < 4; ++j) {
            // 设置输出格式：固定小数点，保留4位小数，总宽度10
            std::cout << std::fixed << std::setw(10) << std::setprecision(4) << transform(i,j);
            if (j < 3) std::cout << ", ";
        }
        std::cout << " |" << std::endl;
    }
    std::cout << "└                                             ┘" << std::endl;
    return transform;
}

// 计算两个区间的交并比 (IoU)
double calculateIoU(double min1, double max1, double min2, double max2) {
    // 计算交集
    double intersection_min = std::max(min1, min2);
    double intersection_max = std::min(max1, max2);
    double intersection = std::max(0.0, intersection_max - intersection_min);
    
    // 计算并集
    double union_min = std::min(min1, min2);
    double union_max = std::max(max1, max2);
    double union_len = union_max - union_min;
    
    // 避免除以零
    if(union_len < EPSILON) return 0.0;
    
    return intersection / union_len;
}


//////////////////////////// VF2改进算法 ////////////////////////////
class VF2LineMatcher {
public:
    const LineGraph& pattern;
    const LineGraph& target;
    std::unordered_map<int, int> mapping;
    //std::vector<std::unordered_map<int, int>> matches;
    std::vector<std::pair<std::unordered_map<int, int>, double>> matches; // 修改为存储匹配及其得分
    std::unordered_set<std::string> seen_matches_keys;
    
    std::string getMatchKey(const std::unordered_map<int, int>& mapping) {
        std::vector<std::pair<int, int>> sorted(mapping.begin(), mapping.end());
        std::sort(sorted.begin(), sorted.end());
        
        std::string key;
        for (const auto& p : sorted) {
            key += std::to_string(p.first) + ":" + std::to_string(p.second) + ";";
        }
        return key;
    }
    
    bool isNewMatch(const std::unordered_map<int, int>& mapping) {
        std::string key = getMatchKey(mapping);
        if (seen_matches_keys.count(key)) {
            return false;
        }
        seen_matches_keys.insert(key);
        return true;
    }
    
    // 计算匹配得分（线段中点连线差异的总和）
    double calculateMatchScore(const std::unordered_map<int, int>& mapping) {
        double score = 0.0;
        
        // 遍历所有模式图的边
        for (const auto& edge : pattern.edges) {
            int p_from = edge.from;
            int p_to = edge.to;
            
            // 检查这条边的两个端点是否都在当前匹配中
            if (mapping.count(p_from) && mapping.count(p_to)) {
                int t_from = mapping.at(p_from);
                int t_to = mapping.at(p_to);
                
                // 计算模式图中点连线
                Point3D p_mid1 = calculateMid_point(pattern.nodes[p_from].segment);
                Point3D p_mid2 = calculateMid_point(pattern.nodes[p_to].segment);
                Point3D p_vec = p_mid2 - p_mid1;
                
                // 计算目标图中点连线
                Point3D t_mid1 = calculateMid_point(target.nodes[t_from].segment);
                Point3D t_mid2 = calculateMid_point(target.nodes[t_to].segment);
                Point3D t_vec = t_mid2 - t_mid1;
                
                // 计算差异：距离差 + 角度差
                double dist_diff = std::abs(p_vec.norm() - t_vec.norm());                
                // 累加到总分
                score += dist_diff ;
            }
        }
        return score;
    }
    ////////////////////////////////////////////////////////////////////////////

    bool nodeCompatible(int p_id, int t_id) const {
        const auto& p_node = pattern.nodes[p_id];
        const auto& t_node = target.nodes[t_id];
        // 新增：跳过已删除节点
        if (p_node.segment.type == -1 || t_node.segment.type ==-1) return false;
        // 类型必须一致
        if(p_node.segment.type != t_node.segment.type) return false;
        
        /////更具现实情况加的判断，并不是相对关系，是空间中的绝对关系
        bool angle_ok = p_node.segment.angleWith(t_node.segment)<NODE_ANGLE_THRESHOLD;

        // 长度差异在阈值内
        bool len_ok = std::abs(p_node.segment.length - t_node.segment.length)<= MATCH_LENGTH_THRESHOLD;
        return angle_ok && len_ok;
    }
    
    bool edgeCompatible(int p_from, int p_to, int t_from, int t_to, std::vector<Point3D>& p_line,  std::vector<Point3D>& t_line,std::vector<std::pair<int,int>>& p_id,std::vector<std::pair<int,int>>& t_id) const {
        // 查找模式图的边
        const GraphEdge* p_edge = nullptr;
        for(const auto& e : pattern.edges) {
            if((e.from == p_from && e.to == p_to) || 
               (e.from == p_to && e.to == p_from)) {
                p_edge = &e;
                break;
            }
        }
        if(!p_edge) return false;
        
        // 查找目标图的边
        const GraphEdge* t_edge = nullptr;
        for(const auto& e : target.edges) {
            if((e.from == t_from && e.to == t_to) || 
               (e.from == t_to && e.to == t_from)) {
                t_edge = &e;
                break;
            }
        }
        if(!t_edge) 
        {
            //std::cout<<p_from<<p_to<<t_from<<t_to<<std::endl;
            return false;
        }
        
        // 比较距离范围和角度
        LineSegment segp1 = pattern.nodes[p_from].segment;
        LineSegment segp2 = pattern.nodes[p_to].segment;
        LineSegment segt1 = target.nodes[t_from].segment;
        LineSegment segt2 = target.nodes[t_to].segment;

        Point3D p1 = calculateMid_point(segp1);
        Point3D p2 = calculateMid_point(segp2);
        Point3D p3 = calculateMid_point(segt1);
        Point3D p4 = calculateMid_point(segt2);

        // std::cout<<calculateIoU(p_edge->min_dist,p_edge->max_dist,t_edge->min_dist,t_edge->max_dist)<<std::endl;
        // bool dist_ok = calculateIoU(p_edge->min_dist,p_edge->max_dist,t_edge->min_dist,t_edge->max_dist)> IOU_THRESHOLD;
        bool dist_ok = std::fabs((p1-p2).norm() - (p3-p4).norm())< A_*std::log(((p1-p2).norm()+(p3-p4).norm())) + B_;
        bool angle_ok = std::abs(p_edge->angle - t_edge->angle) < EDGE_ANGLE_THRESHOLD;

        if (dist_ok && angle_ok)
        {
            p_line.push_back(p2-p1);
            t_line.push_back(p4-p3);
            p_id.push_back({p_from,p_to});
            t_id.push_back({t_from,t_to});
        }
        
        
        return dist_ok && angle_ok;
    }
    
    bool match(int depth, std::unordered_map<int, int> mapping_cur) {

        if(depth == pattern.nodes.size()) return true;
        int p_node_id = depth;           /////////id必须存在，连续
        while(pattern.nodes[p_node_id].segment.type == -1)
        {
            p_node_id++;
            if(p_node_id >= pattern.nodes.size()) break;
        } 
        if(depth >= pattern.nodes.size()) return true;
        
        for(const auto& t_node : target.nodes) 
        {
            //if(matches.size()>1) return false;///多个解则停止
            bool flag = false;
            for (const auto& pair : mapping_cur) 
            {  // 遍历键值对
                if (pair.second == t_node.id) { // 检查值是否匹配
                    flag = true;
                    break;
                }
            }


            if (flag)
            {
                continue;
            }
            
            if(nodeCompatible(p_node_id, t_node.id)) 
            {
                std::cout<<"node matched "<<std::endl;
                // 检查边相容性
                bool feasible = true;
                auto it = pattern.adjacency.find(p_node_id);
                if (it != pattern.adjacency.end()) {
                    std::vector<Point3D> p_line;
                    std::vector<Point3D> t_line;
                    std::vector<std::pair<int,int>> p_id;
                    std::vector<std::pair<int,int>> t_id;

                    for(const auto& p_neigh : it->second) 
                    {
                        if(mapping_cur.count(p_neigh)) 
                        {
                            int t_neigh = mapping_cur[p_neigh];
                            if(!edgeCompatible(p_node_id, p_neigh, t_node.id, t_neigh, p_line, t_line,p_id,t_id))
                            {
                                feasible = false;
                                break;
                            }
                            
                        }
                    }

                    // if (feasible && p_line.size()>1)
                    // {
                    //     //ROS_WARN("in: p_line.size()>1");
                    //     vector<double> diffs1, diffs2;
                    //     if(!canRotateToMatch(p_line,t_line,diffs1,diffs2))   //在二维平面下比较了，所以大图小图xy平面要求差不多平行
                    //     {                             
                    //         continue;
                    //     }
                    // }
                    
                }
            
                if(feasible)
                {
                    //std::cout<<"in: "<<t_node.id<<"  "<<mapping_cur.size()<<std::endl;
                    mapping_cur[p_node_id] = t_node.id;
                    if(match(depth + 1,mapping_cur)) 
                    {
                        if (isNewMatch(mapping_cur)) {
                            double score = calculateMatchScore(mapping_cur);
                            matches.emplace_back(mapping_cur, score);
                        }
                    }
                    mapping_cur.erase(p_node_id);//////////////不要也行，map数据会进行替换！！！
                    //std::cout<<"out: "<<t_node.id<<"  "<<mapping_cur.size()<<std::endl;
                }
            }
        }
        //return p_node_id == pattern.nodes.size();

    }


    VF2LineMatcher(const LineGraph& p, const LineGraph& t)
        : pattern(p), target(t) {}
    
    bool findIsomorphism() {
        return match(0,mapping);
    }
    
    std::unordered_map<int, int> getBestMatch() const {
        if (matches.empty()) return {};
        auto best_match = std::min_element(matches.begin(), matches.end(),
            [](const auto& a, const auto& b) {
                return a.second < b.second;
            });
        
        return best_match->first;
    }


    // 在VF2LineMatcher类中添加这个方法
    Eigen::Matrix4d getBestMatchTransform() const {
        auto best_match = getBestMatch();
        return calculateRelativeTransform(pattern, target, best_match);
    }

    void printMatches() const {
        std::cout << "Found " << matches.size() << " matches:\n";
        for (size_t i = 0; i < matches.size(); ++i) {
            std::cout << "Match " << i + 1 << " (Score: " << matches[i].second << "):\n";
            for (const auto& [p, t] : matches[i].first) {
                std::cout << "  Pattern " << p << " -> Target " << t << "\n";
            }
        }
    }
    void printbestMatch() const {
        auto best_match = getBestMatch();

        for (const auto& [p, t] : best_match) {
            std::cout << "  Pattern " << p << " -> Target " << t << "\n";
        }
    }
};

//////////////////////////// 线段合并 ////////////////////////////
class LineSegmentMender {
private:
    double merge_distance_threshold;    // 合并距离阈值
    double angle_threshold;             // 角度阈值（弧度）

public:
    std::vector<LineSegment> segments;  // 存储所有线段

    LineSegmentMender(double dist_thresh = MERGE_distance_threshold, 
                     double angle_thresh = MERGE_anlge_threshold)
        : merge_distance_threshold(dist_thresh),
          angle_threshold(angle_thresh) {}

    // 清除所有线段
    void clear() {
        segments.clear();
    }
    
    bool overlap( LineSegment& seg1,  LineSegment& seg2)  {

        // 方向必须共线（角度差小于阈值）
        double angle = seg1.angleWith(seg2);
        if (angle > angle_threshold) return false;

        if (seg1.type==0 || seg2.type==0) { 
            return false;
        }  ////垂值线段拿出

        double overlapLength = seg1.projectionOverlapLength(seg2);

        if (overlapLength>0.2)
        {
            return true;
        }
        return false;
    }

    // 判断两条线段是否应该合并（共线且端点距离小于阈值）
    bool shouldMerge( LineSegment& seg1,  LineSegment& seg2)  {

        // 方向必须共线（角度差小于阈值）
        double angle = seg1.angleWith(seg2);
        if (angle > angle_threshold) return false;

        if (seg1.type==0 || seg2.type==0) { 
            return false;
        }  ////垂值线段拿出
        
        // 计算最近端点距离
        double min_dist = std::min({
            (seg1.start - seg2.start).norm(),
            (seg1.start - seg2.end).norm(),
            (seg1.end - seg2.start).norm(),
            (seg1.end - seg2.end).norm()
        });

        double dist_mid = seg1.midDistanceToLine(seg2);
        double dist_2 = seg1.projectionOverlapLength(seg2);

        if ((dist_mid < merge_distance_threshold && min_dist <= merge_distance_threshold) || (dist_mid < merge_distance_threshold && dist_2 > 0.2 ))
        {
            return true;
        }
        
        return false;
    }

    // 合并两条共线且端点接近的线段
    void mergeSegments(LineSegment& existing_seg,  LineSegment& new_seg) {
        // 合并后的线段取两端最远的端点
        std::vector<Point3D> endpoints = {
            existing_seg.start, existing_seg.end,
            new_seg.start, new_seg.end
        };

        // 计算所有端点在现有线段方向上的投影
        Point3D dir = existing_seg.direction;
        Point3D ref_point = existing_seg.start;
        std::vector<double> projections;
        for (const auto& p : endpoints) {
            projections.push_back(dot(p - ref_point, dir));
        }

        // 找到投影最小和最大的端点
        auto [min_proj, max_proj] = std::minmax_element(projections.begin(), projections.end());
        existing_seg.start = endpoints[std::distance(projections.begin(), min_proj)];
        existing_seg.end = endpoints[std::distance(projections.begin(), max_proj)];

        // 更新线段属性
        existing_seg.direction = normalize(existing_seg.end - existing_seg.start);
        existing_seg.length = (existing_seg.end - existing_seg.start).norm();
    }
};

// 全局线段管理器类
class GlobalLineManager {
private:
    std::vector<LineSegment> global_segments;
    LineSegmentMender mender;
    const int max_unmerged_times = 3;  // 允许的最大未合并次数
    std::vector<LineSegment> cur_removed_segments;
    int submapnum = 0;

public:
    // 处理新子地图的线段
    void processSubmap( std::vector<LineSegment>& new_segments) {
        //std::cout<<"first_flag is "<<first_flag<<std::endl;

        std::unordered_set<size_t> merged_indices;
        std::vector<LineSegment> remaining_segments;
        std::vector<LineSegment> removed_segments;

        // 第一阶段：尝试合并新线段到现有线段
        for ( auto& new_seg : new_segments) {
            bool merged = false;
            bool isoverlap = false;

            for (size_t i = 0; i < global_segments.size(); ++i) {
                if (mender.shouldMerge(global_segments[i], new_seg)) {
                    mender.mergeSegments(global_segments[i], new_seg);
                    merged_indices.insert(i);
                    merged = true;
                    break; // 每个新线段只合并一次
                }
            }
            if (!merged) {
                // 新增线段初始计数器为0
                global_segments.push_back(new_seg);
                global_segments.back().unmerged_count = 0;
            }
        }

        // 第二阶段：更新计数器并清理旧线段
        for (size_t i = 0; i < global_segments.size(); ++i) {
            if (merged_indices.count(i)) {
                // 重置合并成功的线段计数器
                global_segments[i].unmerged_count = 0;
                remaining_segments.push_back(global_segments[i]);
            } else {
                // Point3D groundNormal(0, 0, 1);
                // double cosAngle = dot(global_segments[i].direction,groundNormal);
                if (++global_segments[i].unmerged_count >= max_unmerged_times || global_segments[i].type==0 || global_segments[i].need_extern ==false) 
                {
                    removed_segments.push_back(global_segments[i]);
                } 
                else 
                {
                    remaining_segments.push_back(global_segments[i]);
                }
            }
        }
        
                // 更新全局线段容器
        std::cout<<"remaining: "<<remaining_segments.size()<<"  remove:  "<< removed_segments.size()<<"  global: "<< global_segments.size() <<std::endl;
        global_segments.swap(remaining_segments);
        cur_removed_segments.swap(removed_segments);

    }

    void mergeAllPossibleSegments() {
        bool merged;
        do {
            merged = false;
            // 遍历所有线段对
            for (size_t i = 0; i < global_segments.size(); ++i) {
                for (size_t j = i + 1; j < global_segments.size(); ++j) {
                    if (mender.shouldMerge(global_segments[i], global_segments[j])) {
                        // 合并线段
                        mender.mergeSegments(global_segments[i], global_segments[j]);
                        
                        // 移除原来的两条线段
                        // 注意：先移除后面的j，再移除前面的i，避免索引问题
                        global_segments.erase(global_segments.begin() + j);
                        // 标记发生了合并
                        merged = true;
                        // 跳出循环，重新开始检查
                        goto restart;
                    }
                }
            }
            restart:;
        } while (merged);
    }

    std::vector<LineSegment> getGlobalSegments() {

        mergeAllPossibleSegments();//剩余线段合并
        return global_segments;
    }

    // 获取当前维护的全局线段
    const std::vector<LineSegment>& getremoved_segments() const {
        return cur_removed_segments;
    }

    void clear()
    {
        global_segments.clear();
        cur_removed_segments.clear();
    }


private:
    // 处理被移除的线段（示例实现）
    void handleRemovedSegments(const std::vector<LineSegment>& removed) {
        // 这里可以添加将线段移交其他系统的逻辑
        // 例如：保存到持久化存储、发送给其他模块等
        std::cout << "Removed " << removed.size() << " segments:" << std::endl;
        for (const auto& seg : removed) 
        {
            std::cout << "Segment [" << seg.start.x << "," << seg.start.y << "," << seg.start.z
                      << "]->[" << seg.end.x << "," << seg.end.y << "," << seg.end.z 
                      << "] after " << seg.unmerged_count << " unmerged cycles" << std::endl;
        }
    }
};