#include <iostream>
#include <ros/ros.h>
#include <vector>
#include <unordered_map>
#include <unordered_set>
#include <algorithm>
#include <cmath>
#include <limits>
#include <queue>
#include <Eigen/Dense>          // Eigen核心矩阵库
#include <Eigen/SVD>            // 奇异值分解(SVD)
#include <Eigen/Geometry>   

using namespace std;

const double EPSILON = 1e-6;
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

Point3D calculateMid_point(LineSegment seg) {           
    Point3D p;
    p.x = (seg.start.x + seg.end.x) / 2;
    p.y = (seg.start.y + seg.end.y) / 2;
    p.z = (seg.start.z + seg.end.z) / 2;
    return p;
}

 
//////////////////////////// 图结构定义 ////////////////////////////
////边比较参数
const double A_ = 1,  B_ = 1 ;
const double EDGE_ANGLE_THRESHOLD = 30.0 * M_PI/180.0;
const double ANGLE_THRESHOLD = 20.0 * M_PI / 180.0; // 5度的角度误差阈值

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
    double length;
    
    GraphEdge(int f, int t, double dmin, double dmax, double a,double l)
        : from(f), to(t), min_dist(dmin), max_dist(dmax), angle(a), length(l){}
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

        double length = seg1.distanceToLineSegment_frommid(seg2);
        
        edges.emplace_back(from, to, dmin, dmax, angle,length);
        adjacency[from].push_back(to);
        adjacency[to].push_back(from);
    }
    
    const GraphNode* getNode(int id) const {
        if (id < 0 || id >= nodes.size()) return nullptr;
        return &nodes[id];
    }
    
    const GraphEdge* getEdge(int from, int to) const {
        for (const auto& edge : edges) {
            if ((edge.from == from && edge.to == to) || 
                (edge.from == to && edge.to == from)) {
                return &edge;
            }
        }
        return nullptr;
    }
    
    const std::vector<int>* getNeighbors(int id) const {
        auto it = adjacency.find(id);
        if (it != adjacency.end()) return &it->second;
        return nullptr;
    }
    
    size_t nodeCount() const { return nodes.size(); }
    size_t edgeCount() const { return edges.size(); }
};

// 计算两组匹配线段之间的相对位姿，返回4x4变换矩阵
Eigen::Matrix4d calculateRelativeTransform(const LineGraph& pattern, 
                                         const LineGraph& target,
                                         const std::unordered_map<int, int>& matches,
                                         unordered_set<int>& false_ids) {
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
        if (false_ids.count(p_id))
        {
            std::cout<<"error p_id : "<< p_id<<endl;
            continue;
        }
        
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
    // std::cout << "\nEstimated 4x4 Transformation Matrix:" << std::endl;
    // std::cout << "┌                                             ┐" << std::endl;
    // for (int i = 0; i < 4; ++i) {
    //     std::cout << "| ";
    //     for (int j = 0; j < 4; ++j) {
    //         // 设置输出格式：固定小数点，保留4位小数，总宽度10
    //         std::cout << std::fixed << std::setw(10) << std::setprecision(4) << transform(i,j);
    //         if (j < 3) std::cout << ", ";
    //     }
    //     std::cout << " |" << std::endl;
    // }
    // std::cout << "└                                             ┘" << std::endl;
    return transform;
}



class VF2LineMatcher {
private:
    const LineGraph& pattern;   // 小图/模式图
    const LineGraph& target;    // 大图/目标图
    
    // 匹配容忍度参数
    struct Tolerance {
        double length = 1.2;       // 线段长度容差(比例)
        double angle = 20*M_PI/180;    // 角度容差(10度)
        double min_error = 0.4;     // 最小距离容差(绝对值)   
        double edge_angle = 20*M_PI/180; // 边角度容差
    } tolerance;
    
    // 当前匹配状态
    std::unordered_map<int, int> mapping;          // pattern_id -> target_id
    std::unordered_map<int, int> reverse_mapping;  // target_id -> pattern_id
    
    // 所有找到的匹配及其得分
    struct MatchResult {
        std::unordered_map<int, int> mapping;
        double score;
    };
    std::unordered_map<int, int> best_match;
    
    // 预计算的邻居信息
    struct NodeContext {
        std::vector<int> neighbors;
        std::unordered_map<int, const GraphEdge*> edges_to_neighbors;
    };
    std::unordered_map<int, NodeContext> pattern_contexts;
    std::unordered_map<int, NodeContext> target_contexts;
    
        //////////////////////////////////////////////////////// 新增：不匹配点对的哈希表
    std::unordered_set<std::string> mismatched_pairs;

    // 生成点对哈希键
    std::string getPairKey(int pattern_id, int target_id) const {
        return std::to_string(pattern_id) + "_" + std::to_string(target_id);
    }

    // 检查点对是否在不匹配记录中
    bool isPairMismatched(int pattern_id, int target_id) const {
        return mismatched_pairs.count(getPairKey(pattern_id, target_id)) > 0;
    }

    // 记录不匹配点对
    void recordMismatchedPair(int pattern_id, int target_id) {
        mismatched_pairs.insert(getPairKey(pattern_id, target_id));
    }

///////////////刺球图剪枝法////////////////////////////////

    vector<double> normalizeAngles(const vector<Point3D>& points) {
        if (points.empty()) return {};
        
        vector<double> angles;
        for (const auto& seg : points) {
            angles.push_back(seg.getXYAngle());
        }
        sort(angles.begin(), angles.end());
        
        // 顺时针排所有角度
        double front_angle =angles[angles.size()-1]-2 * M_PI;
        for (auto& angle : angles) {
            double angle1 = angle;
            angle -= front_angle;
            front_angle = angle1;
        }
        
        return angles;
    }

    // 检查两个角度差是否在允许误差范围内匹配
    bool angleDiffMatch(double diff1, double diff2) {
        // 处理角度环绕情况
        double diff = fabs(diff1 - diff2);
        return diff <= ANGLE_THRESHOLD;
    }

        // 检查两个刺球图是否可以通过xy平面旋转相互转换（考虑角度误差）
    bool canRotateToMatch(const std::vector<Point3D>& graph1, const std::vector<Point3D>& graph2 ) {
        //if (graph1.size() != graph2.size()) return false;
        if (graph1.size() <=1 && graph2.size() <=1 && graph1.size() == graph2.size())
        {
            return true;
        }
        
        // 标准化两个图形的角度（忽略z坐标）
        auto angles1 = normalizeAngles(graph1);
        auto angles2 = normalizeAngles(graph2);
        
        for (int i=0;i<angles1.size();i++)
        {
            std::cout<<"angle1: "<<angles1[i]<<" " <<std::endl;
        }

        for (int i=0;i<angles2.size();i++)
        {
            std::cout<<"angle2: "<<angles2[i]<<" " <<std::endl;
        }
        // 检查两个角度差序列是否在误差范围内匹配（允许循环移位）
        if (angles1.size() != angles2.size()) return false;
        
        // 尝试所有可能的循环移位
        for (size_t offset = 0; offset < angles2.size(); ++offset) {
            bool match = true;
            for (size_t i = 0; i < angles1.size(); ++i) {
                size_t j = (offset + i) % angles2.size();
                if (!angleDiffMatch(angles1[i], angles2[j])) {
                    match = false;
                    break;
                }
            }
            if (match) return true;
        }
        return false;
    }

////////////////////////////////////

    void precomputeContexts() {
        // 预计算模式图的节点上下文
        for (const auto& node : pattern.nodes) {
            if (node.segment.type == -1) continue; // 跳过无效节点
            
            NodeContext ctx;
            if (auto neighbors = pattern.getNeighbors(node.id)) {
                ctx.neighbors = *neighbors;
                for (int neighbor_id : *neighbors) {
                    if (auto edge = pattern.getEdge(node.id, neighbor_id)) {
                        ctx.edges_to_neighbors[neighbor_id] = edge;
                    }
                }
            }
            pattern_contexts[node.id] = std::move(ctx);
        }
        
        // 预计算目标图的节点上下文
        for (const auto& node : target.nodes) {
            if (node.segment.type == -1) continue; // 跳过无效节点
            
            NodeContext ctx;
            if (auto neighbors = target.getNeighbors(node.id)) {
                ctx.neighbors = *neighbors;
                for (int neighbor_id : *neighbors) {
                    if (auto edge = target.getEdge(node.id, neighbor_id)) {
                        ctx.edges_to_neighbors[neighbor_id] = edge;
                    }
                }
            }
            target_contexts[node.id] = std::move(ctx);
        }
    }
    
    // 计算匹配得分（线段中点连线差异的总和）
    double calculateMatchScore(const std::unordered_map<int, int>& mapping) {
        double score = 0.0;
        
        // 遍历所有模式图的边
        int cnt =0;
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
                
                // 计算差异：距离差
                double dist_diff = std::abs(p_vec.norm() - t_vec.norm());                
                // 累加到总分
                score += dist_diff;
                cnt++;
            }
        }
        return score/cnt;
    }
    
    // 基于节点和边的几何特征筛选候选节点
    std::vector<int> getCandidateNodes(int pattern_id) {
        const GraphNode* pattern_node = pattern.getNode(pattern_id);
        if (!pattern_node) 
        {
            return {};
        }
        std::vector<int> candidates;

        // 获取模式图节点的邻居信息
        const auto& pattern_ctx = pattern_contexts.at(pattern_id);
        

        for (const auto& target_node : target.nodes) {
            if (target_node.segment.type == -1) 
            {
                continue; // 跳过无效节点
            }
            
            // 1. 检查节点本身的几何特征
            if (!isNodeMatch(*pattern_node, target_node)) {
                continue;
            }
            
            // 2. 检查邻居数量和拓扑结构
            const auto& target_ctx = target_contexts.at(target_node.id);
            if (pattern_ctx.neighbors.size() > target_ctx.neighbors.size()) {
                continue; // 邻居数量不足
            }
            
            if (isPairMismatched(pattern_id, target_node.id)) {
                continue;
            }
            
            // 3. 检查已匹配邻居的边特征
            bool neighbor_check_passed = true;
            for (const auto& [pattern_nbr_id, pattern_edge] : pattern_ctx.edges_to_neighbors) {
                if (mapping.count(pattern_nbr_id)) {
                    int target_nbr_id = mapping.at(pattern_nbr_id);
                    if (auto target_edge = target_ctx.edges_to_neighbors.find(target_nbr_id); 
                        target_edge != target_ctx.edges_to_neighbors.end()) {
                        if (!isEdgeMatch(*pattern_edge, *target_edge->second)) {
                            neighbor_check_passed = false;
                            break;
                        }
                    } else {
                        neighbor_check_passed = false;
                        break;
                    }
                }
            }
            
            if (neighbor_check_passed) {
                candidates.push_back(target_node.id);
            }
        }
        
        return candidates;
    }
    
    // 检查两个节点是否匹配
    bool isNodeMatch(const GraphNode& pattern_node, const GraphNode& target_node) const {
        const auto& seg1 = pattern_node.segment;
        const auto& seg2 = target_node.segment;
        
        // 1. 检查线段长度
        double length_diff = std::abs(seg1.length - seg2.length);
        if (length_diff >  tolerance.length) {
            return false;
        }
        
        // 2. 检查线段方向
        double angle = seg1.angleWith(seg2);
        if (angle > tolerance.angle) {
            return false;
        }
        
        return true;
    }
    
    // 检查两条边是否匹配
    bool isEdgeMatch(const GraphEdge& pattern_edge, const GraphEdge& target_edge) const {
        // 1. 检查最小距离
        double min_dist_diff = std::abs(pattern_edge.length - target_edge.length);
        if (min_dist_diff > A_*(pattern_edge.length + target_edge.length)/10 + B_) {
            return false;
        }
        
        // 3. 检查角度
        double angle_diff = std::abs(pattern_edge.angle - target_edge.angle);
        if (angle_diff > tolerance.edge_angle) {
            return false;
        }
        
        return true;
    }
    
    // 检查两个节点匹配的可行性
    bool isFeasible(int pattern_id, int target_id ,int p_count) {
        const auto* pattern_node = pattern.getNode(pattern_id);
        const auto* target_node = target.getNode(target_id);
        if (!pattern_node || !target_node) return false;
     
        // 获取上下文信息
        const auto& pattern_ctx = pattern_contexts.at(pattern_id);
        const auto& target_ctx = target_contexts.at(target_id);
        
        std::vector<Point3D> graph1;
        std::vector<Point3D> graph2;
        // 2. 检查已匹配邻居的连通性和边特征
        for (const auto& [pattern_nbr_id, pattern_edge] : pattern_ctx.edges_to_neighbors) {
            if (mapping.count(pattern_nbr_id)) {
                int target_nbr_id = mapping.at(pattern_nbr_id);
                // 检查目标图中是否有对应连接
                if (auto it = target_ctx.edges_to_neighbors.find(target_nbr_id); 
                    it != target_ctx.edges_to_neighbors.end()) {
                    // 检查边特征是否匹配
                    if (!isEdgeMatch(*pattern_edge, *it->second)) {
                        
                        //std::cout<<"depth: "<<depth<<" is not EdgeMatch" <<" p_nbr id is: "<<pattern_id <<" _"<< pattern_nbr_id<<std::endl;
                        return false;
                    }

                    Point3D midp = calculateMid_point(pattern.nodes[pattern_id].segment);
                    Point3D midp_n = calculateMid_point(pattern.nodes[pattern_nbr_id].segment);
                    Point3D p1 = midp_n - midp;
                    Point3D midt = calculateMid_point(target.nodes[target_id].segment);
                    Point3D midt_n = calculateMid_point(target.nodes[target_nbr_id].segment);
                    Point3D t1 = midt_n - midt;
                    graph1.push_back(p1);
                    graph2.push_back(t1);

                } else {
                    
                    return false; // 没有对应连接
                }
            }
        }


        if (p_count<5)
        {
            // if(!canRotateToMatch(graph1,graph2))
            // {
                
            //     std::cout<<"depth: "<<depth<<" is not canRotateToMatch" <<" p_t id is: "<<pattern_id <<" _"<< target_id<<std::endl;
            //     return false;
            // }else{
            //     return true;
            // } 
        }else{
           return true;
        }
        

    }
    
    int depth =0;
    // 递归匹配函数
    void matchRecursive() {

        if (mapping.size() == pattern.nodeCount()) {
            //double score = calculateMatchScore(mapping);
            all_matches.push_back({mapping, 0});
            return;
        }

        if (mapping.size()>=3 && mapping.size()<=6)
        {
            ////投影误差判断
            unordered_set<int> false_ids;
            Eigen::Matrix4d tran_m =  calculateRelativeTransform(pattern, target, mapping, false_ids);
            double av_error =  evaluateAlignmentError(pattern,target,mapping, tran_m, false_ids);
            if (av_error>3)
            {
                return;
            }
        }
        if (all_matches.size()>=20 && pattern.nodeCount()<=3)//防止节点数少产生的多次递归
        {
            return;
        }
        
        // 选择模式图中未匹配的节点(优先选择约束强的节点)
        std::vector<int> best_candidates;
        int pattern_id = selectNextPatternNode(best_candidates);
        if (pattern_id == -1) return;

        // 尝试每个候选节点
        for (int target_id : best_candidates) {
            // 检查目标图节点是否已被匹配
            if (reverse_mapping.count(target_id)) {
                continue;
            }
            //std::cout<<"444 "<<std::endl;
            // 检查可行性
            if (isFeasible(pattern_id, target_id,pattern.nodeCount())) {
                // 添加匹配
                mapping[pattern_id] = target_id;
                reverse_mapping[target_id] = pattern_id;
                
                depth++;
                // 递归匹配
                matchRecursive();
                
                depth--;
                //std::cout<<"depth: "<<depth<<" mapping size: "<< mapping.size() <<std::endl;
                // 回溯
                mapping.erase(pattern_id);
                reverse_mapping.erase(target_id);
                
            }else{
                recordMismatchedPair(pattern_id, target_id);
            }
        }
    }
    
    // 选择下一个要匹配的模式图节点(使用MRV启发式)
    int selectNextPatternNode( std::vector<int>& best_candidates) {
        int best_id = -1;
        size_t min_candidates = std::numeric_limits<size_t>::max();
        // 遍历所有未匹配的模式图节点
        for (const auto& node : pattern.nodes) {
            if (node.segment.type == -1) continue; // 跳过无效节点
            if (mapping.count(node.id)) continue;  // 跳过已匹配节点
            
            // 估计候选节点数量
            std::vector<int> candidates = getCandidateNodes(node.id);
            // 选择候选最少的节点(MRV启发式)
            if (candidates.size() < min_candidates) {
                min_candidates = candidates.size();
                best_candidates = candidates;
                best_id = node.id;
            }
            // best_id = node.id;
            // break;
        }
        
        return best_id;
    }
    

    // 计算变换后的线段中点误差
    double evaluateAlignmentError(const LineGraph& pattern,
                                const LineGraph& target,
                                const std::unordered_map<int, int>& matches,
                                const Eigen::Matrix4d& transform,
                                std::unordered_set<int>& false_ids) {  // 注意移除了const
        double total_error = 0.0;
        int count = 0;
        for (const auto& [pattern_id, target_id] : matches) {
            const auto* pattern_node = pattern.getNode(pattern_id);
            const auto* target_node = target.getNode(target_id);
            
            if (pattern_node && target_node) {
                // 获取线段中点
                Point3D pattern_mid = calculateMid_point(pattern_node->segment);
                Point3D target_mid = calculateMid_point(target_node->segment);
                
                // 将模式图中点转为齐次坐标并应用变换
                Eigen::Vector4d pattern_homogeneous(pattern_mid.x, pattern_mid.y, pattern_mid.z, 1.0);
                Eigen::Vector4d transformed_homogeneous = transform * pattern_homogeneous;
                
                // 转回3D坐标
                Eigen::Vector3d transformed_mid = transformed_homogeneous.head<3>() / transformed_homogeneous.w();
                
                // 计算误差
                double error = (transformed_mid - Eigen::Vector3d(
                    target_mid.x, target_mid.y, target_mid.z)).norm();

                if (error > tolerance.min_error) {
                    false_ids.insert(pattern_id);
                }
                
                total_error += error;
                count++;
            }
        }

        return  total_error/count;
    }


    
public:

    std::vector<MatchResult> all_matches;
    VF2LineMatcher(const LineGraph& pattern, const LineGraph& target)
        : pattern(pattern), target(target) {
        precomputeContexts();
    }
    
    
    // 设置匹配容忍度参数
    void setTolerance(double length, double angle, double min_error, double edge_angle) {
        tolerance.length = length;
        tolerance.angle = angle;
        tolerance.min_error = min_error;
        tolerance.edge_angle = edge_angle;
    }

        // 获取最佳匹配（得分最低的）
    double min_score_thred = 1;
    double min_error_thred = 3;
    int max_error_evaluate_num = 10;
    std::unordered_map<int, int>  getBestMatch() {
        if (all_matches.empty()) return {};
        
        int best_id = -1;
        double min_error = 2.0;
        double min_score = 2.0;
        for (int i=0;i<all_matches.size();i++) {
            if (all_matches[i].score > min_score_thred) {
                continue;
            }


            std::cout << "输出满足score匹配节点:  "  << "\n";
            for ( auto& [p, t] : all_matches[i].mapping) {
                std::cout << "  Pattern " << p << " -> Target " << t << "\n";
            }
            ////投影误差判断
            unordered_set<int> false_ids;
            Eigen::Matrix4d tran_m =  calculateRelativeTransform(pattern, target, all_matches[i].mapping,false_ids);
            double av_error =  evaluateAlignmentError(pattern,target,all_matches[i].mapping, tran_m, false_ids);
            if (av_error>min_error_thred)
            {
                std::cout << "不满足av_error匹配节点误差:  "  << "\n";
                std::cout << "  av_error " << av_error << "\n";
                continue;
            }

            std::cout << "满足av_error匹配节点误差:  "  << "\n";
            std::cout << "  av_error " << av_error << "\n";

            if (av_error < min_error)
            {
                best_id = i;
                min_error = av_error;
            }
        }

        if (best_id==-1)
        {
            best_match = {};
        }else{
            best_match = all_matches[best_id].mapping;
        }
        return  best_match;

    }

    void printbestMatch()  {
        if (best_match.size()==0)
        {
            return;
        }
        for ( auto& [p, t] : best_match) {
            std::cout << "  Pattern " << p << " -> Target " << t << "\n";
        }
    }
    
    // 执行匹配并返回最佳结果
    void findBestMatch() {
        all_matches.clear();
        mapping.clear();
        reverse_mapping.clear();
        mismatched_pairs.clear();
        
        matchRecursive();
        return;
        // if (pattern.nodeCount() <= 15) {
        //     matchRecursive();
        // }

        // if (all_matches.empty() || pattern.nodeCount() > 15)
        // {
        //     for (int k = 0; k < 2; k++)
        //     {
        //         std::vector<int> selected_ids;
        //         for (int i = k;  i < pattern.nodeCount();) {
        //             selected_ids.push_back(pattern.nodes[i].id);
        //             i = i+2;
        //         }

        //         // 创建子图并保持拓扑结构
        //         LineGraph temp_pattern;
        //         std::unordered_set<int> selected_set(selected_ids.begin(), selected_ids.end());
        //         unordered_map<int,int> id_map;
        //         unordered_map<int,int> id_map2;
        //         // 添加选中的节点
        //         int cnt_id=0;
        //         for (int id : selected_ids) {
        //             const auto* node = pattern.getNode(id);
        //             if (node) {
        //                 id_map[cnt_id] = id;
        //                 id_map2[id] = cnt_id;
        //                 temp_pattern.addNode(cnt_id, node->segment);
        //                 cnt_id++;
        //             }
        //         }

        //         // 添加这些节点之间的所有边
        //         for (int i = 0; i < selected_ids.size(); ++i) {
        //             if (auto neighbors = pattern.getNeighbors(selected_ids[i])) {
        //                 for (int neighbor_id : *neighbors) {
        //                     if (selected_set.count(neighbor_id)) {
        //                         temp_pattern.addEdge(id_map2[selected_ids[i]], id_map2[neighbor_id]);
        //                     }
        //                 }
        //             }
        //         }

        //         // 执行匹配
        //         VF2LineMatcher temp_matcher(temp_pattern, target);
        //         temp_matcher.setTolerance(tolerance.length, tolerance.angle, 
        //                                 tolerance.min_error, tolerance.edge_angle);
        //         temp_matcher.matchRecursive();

        //         // 转移匹配结果
        //         if (!temp_matcher.all_matches.empty()) {
        //             for (const auto& result : temp_matcher.all_matches)
        //             {
        //                 // 创建新的映射，将子图节点ID转换为原图节点ID
        //                 std::unordered_map<int, int> original_mapping;
        //                 for (const auto& [p, t] : result.mapping)
        //                 {
        //                     original_mapping[id_map[p]] = t;
        //                 }
                        
        //                 // 添加转换后的映射到结果中
        //                 all_matches.push_back({original_mapping, result.score});
        //                 return;
        //             }
                    
        //             std::cout << "使用前" << selected_ids.size() << "个节点匹配成功" << endl;
        //         } else {
        //             std::cout << "匹配失败，尝试二次匹配..." << endl;
        //         }
        //     }
        // }
        
    }
    
    // 在VF2LineMatcher类中添加这个方法
    Eigen::Matrix4d getBestMatchTransform() {
        if (all_matches.empty()) return {};
        // auto best_match = getBestMatch();
        if (best_match.size()==0)
        {
             return Eigen::Matrix4d::Zero(); // 返回全零矩阵
        }
        ////投影误差判断
        unordered_set<int> false_ids2;
        Eigen::Matrix4d tran_m =  calculateRelativeTransform(pattern, target, best_match,false_ids2);
        unordered_set<int> false_ids3;
        double av_error =  evaluateAlignmentError(pattern,target,best_match, tran_m, false_ids3);
        cout<<"  av_error: "<<av_error<<endl;

        return calculateRelativeTransform(pattern, target, best_match,false_ids3);

    }

    // 获取所有匹配结果（按得分排序）
    std::vector<std::pair<std::unordered_map<int, int>, double>> getAllMatches() const {
        std::vector<std::pair<std::unordered_map<int, int>, double>> result;
        for (const auto& match : all_matches) {
            result.emplace_back(match.mapping, match.score);
        }
        
        // 按得分从低到高排序
        std::sort(result.begin(), result.end(), 
            [](const auto& a, const auto& b) {
                return a.second < b.second;
            });
        
        return result;
    }
};