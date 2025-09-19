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

Point3D calculateMid_point(LineSegment seg) {           
    Point3D p;
    p.x = (seg.start.x + seg.end.x) / 2;
    p.y = (seg.start.y + seg.end.y) / 2;
    p.z = (seg.start.z + seg.end.z) / 2;
    return p;
}

 
//////////////////////////// 图结构定义 ////////////////////////////
////边比较参数
const double A_ = 0.3,  B_ = 1.5;
const double C_ = 0.3,  D_ = 0.2 ;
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
    int nodes_count;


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
    
    void update_nodesize()
    {
        nodes_count = 0;
        for (auto it = nodes.begin(); it != nodes.end(); it++)
        {
            if (it->segment.type== -1)
            {
                continue;
            }
            nodes_count++;
        }
    }

    size_t nodeCount() const { return nodes_count; }
    size_t edgeCount() const { return edges.size(); }
};
double computation_time_ms =0;
double calculateNormalizedAlignmentError(
    double& pre_succmatch,
    const LineGraph& pattern,
    const LineGraph& target,
    const std::unordered_map<int, int>& matches) 
{
    if (matches.empty()) return std::numeric_limits<double>::max();
     auto start_time = std::chrono::high_resolution_clock::now();

    // 1. 计算所有匹配线段的中点
    std::vector<Eigen::Vector3d> pattern_points, target_points;
    Eigen::Vector3d pattern_center(0,0,0), target_center(0,0,0);

    for (const auto& [p_id, t_id] : matches) {
        // 计算中点并转换为Eigen格式
        Point3D p_mid = calculateMid_point(pattern.nodes.at(p_id).segment);
        Point3D t_mid = calculateMid_point(target.nodes.at(t_id).segment);
        
        Eigen::Vector3d p(p_mid.x, p_mid.y, p_mid.z);
        Eigen::Vector3d t(t_mid.x, t_mid.y, t_mid.z);
        
        pattern_points.push_back(p);
        target_points.push_back(t);
        pattern_center += p;
        target_center += t;

        double dis = (p_mid-t_mid).norm();
    }

    // 2. 计算中心点并归一化坐标
    pattern_center /= matches.size();
    target_center /= matches.size();
    
    std::vector<Eigen::Vector3d> norm_pattern, norm_target;
    for (size_t i = 0; i < pattern_points.size(); ++i) {
        norm_pattern.push_back(pattern_points[i] - pattern_center);
        norm_target.push_back(target_points[i] - target_center);
    }

    // 3. 计算旋转矩阵（仅用归一化坐标）
    Eigen::Matrix3d H = Eigen::Matrix3d::Zero();
    for (size_t i = 0; i < norm_pattern.size(); ++i) {
        H += norm_pattern[i] * norm_target[i].transpose();
    }

    Eigen::JacobiSVD<Eigen::Matrix3d> svd(H, Eigen::ComputeFullU | Eigen::ComputeFullV);
    Eigen::Matrix3d R = svd.matrixV() * svd.matrixU().transpose();
    if (R.determinant() < 0) {  // 处理反射情况
        Eigen::Matrix3d V = svd.matrixV();
        V.col(2) *= -1;
        R = V * svd.matrixU().transpose();
    }
    auto end_time = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::microseconds>(end_time - start_time);
    computation_time_ms = duration.count() / 1000.0; // 转换为毫秒

    // 4. 计算归一化坐标的旋转误差（不包含平移）
    double error = 0.0;
    double num_matchsuccess = 0.0;
    for (size_t i = 0; i < norm_pattern.size(); ++i) {
        double error0 = (R * norm_pattern[i] - norm_target[i]).norm();
        error += error0;
    
        if (error0 < 0.15)
        {
            num_matchsuccess++;
            std::cout<<num_matchsuccess <<std::endl;
        }
        
    }
    pre_succmatch = num_matchsuccess/norm_pattern.size();
    double error1 = error / norm_pattern.size();  // 返回平均误差
    // double error2 = calculateMatchScore(matches);
    return error1;
}

class VF2LineMatcher {
private:
    LineGraph& pattern;   // 小图/模式图
    LineGraph& target;    // 大图/目标图
    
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

    
    std::vector<std::vector<int>> pattern_node_candidates;  // 存储所有模式节点的候选节点
    std::unordered_map<int, size_t> candidate_counts;       // 存储每个模式节点的候选数量
    
///////////////
    std::unordered_set<int> skipped_nodes_;  // 存储跳过的节点
    int max_skipped_ = 2;                   // 最大允许跳过的节点数
    int min_match_nodes_ = 3;                // 最小匹配节点数
    int current_skipped_ = 0;                // 当前跳过的节点计数


    ////////////////////////////////////////////////////////////////////////////////////
    double calculateSignedAngle3D(const Point3D& v1, const Point3D& v2, const Point3D& normal) {
        // 1. 计算夹角（无符号）
        double cos_theta = dot(v1,v2) / (v1.norm() * v2.norm());
        if (cos_theta > 1.0) cos_theta = 1.0;
        if (cos_theta < -1.0) cos_theta = -1.0;
        
        double angle = std::acos(cos_theta);
        
        
        // 2. 判断旋转方向（叉积方向与法向量是否一致）
        Point3D cross1 = cross(v1,v2);
        double direction = dot(cross1,normal);
        
        // 3. 返回有符号夹角
        if (direction < 0) {
            angle = -angle;
        }

        if(abs(angle) > 2.8)
        {
            return abs(angle);
        }else{
            return angle;
        }
    }


    bool compareAngles3D(
        const std::vector<Point3D>& graph1,
        const std::vector<Point3D>& graph2,
        const Point3D& normal) {
        if (graph1.size() != graph2.size()) {
            return false;
        }
        
        if (graph1.size() < 2) {
            return true; // 少于2个向量，无法计算夹角
        }
        
        for (size_t i = 0; i < graph1.size() - 1; ++i) {
            // 计算 graph1 的相邻向量夹角
            double angle1 = calculateSignedAngle3D(graph1[i], graph1[i+1], normal);
            
            // 计算 graph2 的相邻向量夹角
            double angle2 = calculateSignedAngle3D(graph2[i], graph2[i+1], normal);

            //std::cout<<"angle1: "<<angle1<<" angle2: "<<angle2<<" " <<std::endl;
            
            // 比较差异
            if (std::abs(angle1 - angle2) > std::max(D_, C_*abs(angle1))) {
                return false;
            }
        }
        
        return true;
    }

//////////////////////////////////新加：节点特征挑选
    struct EdgeAngleInfo {
        double angle;          // Angle with the shortest edge
        double other_length;   // Length of the other edge forming this angle
    };
    struct NodeEdgeInfo {
        std::vector<Point3D> t_edges_points; // Angles with shortest edge and other edge lengths
    };

    struct PatternNodeEdgeInfo {
        double shortest_length;       // Length of the shortest connected edge
        double longest_length;        // Length of the longest connected edge
        double angle_between;         // Angle between shortest and longest edges
        double shortest_id;      
        double longest_id;        
        std::vector<Point3D> p_edges_points;
    };

    std::unordered_map<int, PatternNodeEdgeInfo> P_node_edge_infos;  // For pattern graph nodes
    std::unordered_map<int, NodeEdgeInfo> T_node_edge_infos;
    std::unordered_map<int, PatternNodeEdgeInfo> P_node_edge_infos_copy;  // For pattern graph nodes
//////////////////////////////////////////////////////////////////
    void precomputeContexts() {
        // 预计算模式图的节点上下文
        for ( auto& node : pattern.nodes) {
            if (node.segment.type == -1) continue; // 跳过无效节点
            
            NodeContext ctx;
            PatternNodeEdgeInfo info;
            double shortest_length = std::numeric_limits<double>::max();
            int shortest_edge_neighbor = -1;
            double longest_length = 0;
            int longest_edge_neighbor = -1;

            Point3D p_mid = calculateMid_point(node.segment);   

            if (auto neighbors = pattern.getNeighbors(node.id)) {
                ctx.neighbors = *neighbors;
                for (int neighbor_id : *neighbors) {
                    if (auto edge = pattern.getEdge(node.id, neighbor_id)) {
                        ctx.edges_to_neighbors[neighbor_id] = edge;
                        ////新加
                        if (edge->length < shortest_length) {
                            shortest_length = edge->length;
                            shortest_edge_neighbor = neighbor_id;
                        }

                        if (edge->length > longest_length) {
                            longest_length = edge->length;
                            longest_edge_neighbor = neighbor_id;
                        }
                        
                        auto node_neg = pattern.getNode(neighbor_id);
                        Point3D p_mid1 = calculateMid_point(node_neg->segment);
                        info.p_edges_points.push_back(p_mid1-p_mid);                         
                    }
                }
                Point3D p_mid = calculateMid_point(node.segment); 
                // 新加
                if (shortest_edge_neighbor != -1 && longest_edge_neighbor != -1) {
                    info.shortest_length = shortest_length;
                    info.longest_length = longest_length;
                    info.shortest_id = shortest_edge_neighbor;
                    info.longest_id = longest_edge_neighbor;
                    auto node_s = pattern.getNode(shortest_edge_neighbor);
                    Point3D p_mid1 = calculateMid_point(node_s->segment); 

                    auto node_l = pattern.getNode(longest_edge_neighbor);
                    Point3D p_mid2 = calculateMid_point(node_l->segment); 

                    Point3D nomal = {0,0,1};
                    double angle = calculateSignedAngle3D(p_mid1-p_mid, p_mid2-p_mid, nomal);//先短后长
                    info.angle_between = angle;
                }

            }else{
                node.segment.type = -1;
            }
            P_node_edge_infos_copy[node.id] = std::move(info);
            P_node_edge_infos[node.id] = P_node_edge_infos_copy[node.id];  // 复制
            pattern_contexts[node.id] = std::move(ctx);
        }
        pattern.update_nodesize();
        // 预计算目标图的节点上下文
        for (const auto& node : target.nodes) {
            if (node.segment.type == -1) continue;
            
            NodeContext ctx;
            NodeEdgeInfo info;
            
            Point3D t_mid = calculateMid_point(node.segment);

            if (auto neighbors = target.getNeighbors(node.id)) {
                ctx.neighbors = *neighbors;
                
                // First pass: find shortest edge
                for (int neighbor_id : *neighbors) {
                    if (auto edge = target.getEdge(node.id, neighbor_id)) {
                        ////要去除横着的线段
                        if(target.getNode(neighbor_id)->segment.type == -1 || target.getNode(neighbor_id)->segment.type == 1)
                            continue;
                        
                        ////要去除横着的线段
                        ctx.edges_to_neighbors[neighbor_id] = edge;

                        Point3D t_mid1 = calculateMid_point(target.nodes[neighbor_id].segment);
                        info.t_edges_points.push_back(t_mid1-t_mid);

                    }
                }
   
            }
            
            T_node_edge_infos[node.id] = info;
            target_contexts[node.id] = std::move(ctx);
        }
    }
    
    // 计算匹配得分（线段中点连线差异的总和）
    double calculateMatchScore(const std::unordered_map<int, int>& mapping_cur) {
        double score = 0.0;
        
        // 遍历所有模式图的边
        int cnt =0;
        for (const auto& edge : pattern.edges) {
            int p_from = edge.from;
            int p_to = edge.to;
            
            // 检查这条边的两个端点是否都在当前匹配中
            if (mapping_cur.count(p_from) && mapping_cur.count(p_to)) {
                int t_from = mapping_cur.at(p_from);
                int t_to = mapping_cur.at(p_to);
                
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

    void updatePatternContexts() {
        P_node_edge_infos = P_node_edge_infos_copy;
       // 1. 更新P_node_edge_infos
        bool flag_changed = false;
        for (auto& [node_id, info] : P_node_edge_infos) {
            if(skipped_nodes_.count(node_id)) continue;
            // 检查最短边节点是否被跳过
            if (skipped_nodes_.count(info.shortest_id) > 0) {
                // 需要重新计算最短边
                double shortest_length = std::numeric_limits<double>::max();
                int shortest_id = -1;
                
                const auto& ctx = pattern_contexts[node_id];
                for (const auto& [neighbor_id, edge] : ctx.edges_to_neighbors) {
                    if(skipped_nodes_.count(neighbor_id)) continue;
                    if (edge->length < shortest_length) {
                        shortest_length = edge->length;
                        shortest_id = neighbor_id;
                    }
                }
                
                info.shortest_length = shortest_length;
                info.shortest_id = shortest_id;
                flag_changed = true;
            }

            // 检查最长边节点是否被跳过
            if (skipped_nodes_.count(info.longest_id) > 0) {
                // 需要重新计算最长边
                double longest_length = 0;
                int longest_id = -1;
                
                const auto& ctx = pattern_contexts[node_id];
                for (const auto& [neighbor_id, edge] : ctx.edges_to_neighbors) {
                    if(skipped_nodes_.count(neighbor_id)) continue;
                    if (edge->length > longest_length) {
                        longest_length = edge->length;
                        longest_id = neighbor_id;
                    }
                }
                
                info.longest_length = longest_length;
                info.longest_id = longest_id;
                flag_changed = true;
            }

            // 如果最短或最长边被更新，需要重新计算angle_between
            if (flag_changed) {
                
                if (info.shortest_id != -1 && info.longest_id != -1) {
                    const auto& node = pattern.nodes[node_id];
                    Point3D p_mid = calculateMid_point(node.segment);
                    
                    const auto& node_s = pattern.nodes[info.shortest_id];
                    Point3D p_mid1 = calculateMid_point(node_s.segment);

                    const auto& node_l = pattern.nodes[info.longest_id];
                    Point3D p_mid2 = calculateMid_point(node_l.segment);

                    Point3D normal = {0, 0, 1};
                    info.angle_between = calculateSignedAngle3D(p_mid1-p_mid, p_mid2-p_mid, normal);
                } else {
                    info.angle_between = 0; // 无效值
                }
            }
            // std::cout<<"pattern id is: "<<node_id<<" " <<std::endl;
            // std::cout<<"shortest id : "<<info.shortest_id<<" " <<std::endl;
            // std::cout<<"longest id : "<<info.longest_id<<" " <<std::endl;
            // std::cout<<"pattern_info.angle_between: "<<info.angle_between<<" " <<std::endl;

        }
    }

    double thredback(double length)
    {
        if(length >10)
        {
            return 2;
        }
        else if(length > 4)
        {
            return 1;
        }else{
            return max(0.3*length,0.2);
        }
        
    }

    // 基于节点和边的几何特征筛选候选节点
    std::vector<int> getCandidateNodes(int pattern_id) {
        const GraphNode* pattern_node = pattern.getNode(pattern_id);

        std::vector<int> candidates;
        // 获取模式图节点的邻居信息
        const auto& pattern_ctx = pattern_contexts.at(pattern_id);
        int skipped_neighbors = 0;
        for(auto& neighbor_id : pattern_ctx.neighbors) {
            if (skipped_nodes_.count(neighbor_id) > 0) {
                skipped_neighbors++;
            }
        }
        const auto& pattern_info = P_node_edge_infos.at(pattern_id);
        // std::cout<<"pattern id: "<<pattern_id<<" " <<std::endl;
        // std::cout<<"pattern_info.angle_between: "<<pattern_info.angle_between<<" " <<std::endl;
        // std::cout<<"pattern_info.shortest_length: "<<pattern_info.shortest_length<<" " <<std::endl;
        // std::cout<<"pattern_info.longest_length: "<<pattern_info.longest_length<<" " <<std::endl;
        
        for (const auto& target_node : target.nodes) {
            if (target_node.segment.type == -1 || target_node.segment.type == 1) 
            {
                continue; // 跳过无效节点和横的线段
            }
            
            // 1. 检查节点本身的几何特征
            if (!isNodeMatch(*pattern_node, target_node)) {
                continue;
            }
            
            // 2. 检查邻居数量和拓扑结构
            const auto& target_ctx = target_contexts.at(target_node.id);
            if (pattern_ctx.edges_to_neighbors.size()-skipped_neighbors > target_ctx.edges_to_neighbors.size()) {
                continue; // 邻居数量不足
            }
            ///////////////////////////////新加
            const auto& target_info = T_node_edge_infos.at(target_node.id);
            

            vector<Point3D> t_toshortedge;
            vector<Point3D> t_tolongedge;
            for ( auto& target_point : target_info.t_edges_points) {
                // 检查角度差和边长比例
                if (std::abs(target_point.norm()- pattern_info.shortest_length)< thredback(pattern_info.shortest_length)){
                    t_toshortedge.push_back(target_point);
                }

                if(std::abs(target_point.norm()- pattern_info.longest_length)< thredback(pattern_info.longest_length))
                {
                    t_tolongedge.push_back(target_point);
                }
            }
            
            bool angle_check_passed = false;// 检查角度差是否在允许范围内
            if (t_tolongedge.empty()||t_toshortedge.empty())
            {
                continue;
            }
            
            // std::cout<<"target id: "<<target_node.id<<" " <<std::endl;
            // for (size_t count = 0; count < t_toshortedge.size(); count++)
            // {
            //     std::cout<<"t_toshortedge: "<<t_toshortedge[count].norm()<<" " <<std::endl;
            // }
            // for(int i =0;i<t_tolongedge.size();i++)
            // {
            //     std::cout<<"t_tolongedge: "<<t_tolongedge[i].norm()<<" " <<std::endl;
            // }

            for(int i=0;i<t_toshortedge.size();i++)
            {
                for (int j = 0; j < t_tolongedge.size(); j++)
                {
                    double angle_cur = calculateSignedAngle3D(t_toshortedge[i], t_tolongedge[j], {0,0,1});
                    if(abs(angle_cur-pattern_info.angle_between)<max(0.3*abs(pattern_info.angle_between),0.2))
                    {
                        angle_check_passed = true;
                        break;
                    }
                }

                if(angle_check_passed) break;
                
            }
            if (angle_check_passed) {
                candidates.push_back(target_node.id);
            }
            
        }
        
        return candidates;
    }

    void computeAllCandidates() {
        // 不需要再resize，因为已经在构造函数初始化了大小
        for (const auto& node : pattern.nodes) {
            if (node.segment.type == -1 || skipped_nodes_.count(node.id)) {
                pattern_node_candidates[node.id].clear();  // 确保无效节点候选为空
                candidate_counts[node.id] = 0;
                continue;
            }
            
            auto candidates = getCandidateNodes(node.id);
            pattern_node_candidates[node.id] = std::move(candidates);  // 使用移动语义
            candidate_counts[node.id] = pattern_node_candidates[node.id].size();
        }
    }

   void selectFirstNode() {
        first_node_id = -1;
        size_t min_candidates = std::numeric_limits<size_t>::max();

        // 1. 找出候选最少的节点
        for (const auto& [node_id, count] : candidate_counts) {
            if(count==0) continue;
            if (count < min_candidates) {
                min_candidates = count;
                first_node_id = node_id;
            }
        }

        // 2. 如果没有有效节点，尝试其他选择策略
        if (first_node_id == -1 || min_candidates == 0) {
            ROS_WARN("Using fallback node selection strategy");
            return;
        }

        // 3. 设置首个节点和候选
        first_candidates = pattern_node_candidates[first_node_id];
        std::cout << "Selected first node: " << first_node_id 
                  << " with " << min_candidates << " candidates" << std::endl;
    }
    
    // 检查两个节点是否匹配
    bool isNodeMatch(const GraphNode& pattern_node, const GraphNode& target_node) const {
        const auto& seg1 = pattern_node.segment;
        const auto& seg2 = target_node.segment;
        
        if(seg1.type!=seg2.type) return false;
        // 1. 检查线段长度
        double length_diff = std::abs(seg1.length - seg2.length);
        if (length_diff >  tolerance.length) {
            return false;
        }
        
        return true;
    }
    
    // 检查两条边是否匹配
    bool isEdgeMatch(const GraphEdge& pattern_edge, const GraphEdge& target_edge) const {
        // 1. 检查最小距离
        double min_dist_diff = std::abs(pattern_edge.length - target_edge.length);
        if (pattern_edge.length>10)
        {
            if (min_dist_diff > 2 ) {
                return false;
            }
        }else if(pattern_edge.length>4){

            if (min_dist_diff > 1) {
                return false;
            }
        }else{
            if (min_dist_diff > A_*pattern_edge.length) {
                return false;
            }
        }
        
        // 3. 检查角度
        double angle_diff = std::abs(pattern_edge.angle - target_edge.angle);
        if (angle_diff > tolerance.edge_angle) {
            return false;
        }
        
        return true;
    }
    
    std::vector<int> getCandidateNodes_match(int pattern_id) {
        const GraphNode* pattern_node = pattern.getNode(pattern_id);
        if (!pattern_node) return {};

        std::vector<int> candidates;
        const auto& pattern_ctx = pattern_contexts.at(pattern_id);

        // 1. 收集所有已匹配邻居的 target_nbr_id 及其边
        std::unordered_map<int, const GraphEdge*> matched_neighbors;
        for (const auto& [pattern_nbr_id, pattern_edge] : pattern_ctx.edges_to_neighbors) {
            if (mapping.count(pattern_nbr_id)) {
                int target_nbr_id = mapping.at(pattern_nbr_id);
                if (target_contexts.count(target_nbr_id)) {
                    matched_neighbors[target_nbr_id] = pattern_edge;
                }
            }
        }

        if(matched_neighbors.empty())   {
            return {};
        }

        // 2. 遍历目标图中所有可能匹配的节点
        for ( auto& target_node_id : pattern_node_candidates[pattern_id]) {
            auto target_node = target.nodes[target_node_id];
            if (target_node.segment.type == -1 || target_node.segment.type == 1) {
                continue; // 跳过无效节点
            }

            // 2.1 检查节点基本匹配条件（长度、类型等）
            if (!isNodeMatch(*pattern_node, target_node)) {
                continue;
            }

            const auto& target_ctx = target_contexts.at(target_node_id);
            std::vector<Point3D> graph1, graph2; // 用于角度比较

            // 2.2 检查已匹配邻居的边和角度
            bool is_feasible = true;
            for (const auto& [target_nbr_id, pattern_edge] : matched_neighbors) {
                // 检查目标图中是否有对应连接
                auto target_edge_it = target_ctx.edges_to_neighbors.find(target_nbr_id);
                if (target_edge_it == target_ctx.edges_to_neighbors.end()) {
                    is_feasible = false;
                    break;
                }

                // 检查边匹配
                if (!isEdgeMatch(*pattern_edge, *target_edge_it->second)) {
                    is_feasible = false;
                    break;
                }

                // 收集角度比较所需的向量
                Point3D p_mid = calculateMid_point(pattern_node->segment);
                Point3D p_nbr_mid = calculateMid_point(pattern.nodes[pattern_edge->from == pattern_id ? pattern_edge->to : pattern_edge->from].segment);
                graph1.push_back(p_nbr_mid - p_mid);

                Point3D t_mid = calculateMid_point(target_node.segment);
                Point3D t_nbr_mid = calculateMid_point(target.nodes[target_edge_it->first].segment);
                graph2.push_back(t_nbr_mid - t_mid);
            }

            // 2.3 检查角度一致性
            if (is_feasible && !compareAngles3D(graph1, graph2, {0, 0, 1})) {
                is_feasible = false;
            }

            // 2.4 如果通过所有检查，加入候选列表
            if (is_feasible) {
                candidates.push_back(target_node_id);
            }
        }

        return candidates;
    }


    // 选择下一个要匹配的模式图节点(使用MRV启发式)
    int selectNextPatternNode(std::vector<int>& best_candidates) {
        int best_id = -1;
        size_t min_candidates = std::numeric_limits<size_t>::max();
        best_candidates.clear(); // 清空输出参数
        
        for (auto& node : pattern.nodes) {
            if (node.segment.type == -1 || mapping.count(node.id) || skipped_nodes_.count(node.id)) {
                continue;
            }
            auto neighbors = pattern.getNeighbors(node.id);
            if (!neighbors || neighbors->empty()) {
                node.segment.type = -1;
                pattern.update_nodesize();
                continue;
            }
            
            std::vector<int> candidates = getCandidateNodes_match(node.id);
            
            // 优先选择候选最少且不为空的节点
            if (!candidates.empty() && candidates.size() < min_candidates) {
                min_candidates = candidates.size();
                best_candidates = std::move(candidates); // 避免复制
                best_id = node.id;
                
                // 如果找到只有一个候选的节点，可以提前返回
                if (min_candidates == 1) break;
            }
        }
        
        return best_id;
    }
   

    int depth =0;
    // 递归匹配函数
    void matchRecursive() {
        // 终止条件：已处理所有节点（匹配或跳过）
        if (mapping.size() + skipped_nodes_.size() >= pattern.nodeCount()) {
            // 检查是否达到最小匹配节点数要求
            if (mapping.size() >= min_match_nodes_) {
                double score = calculateMatchScore(mapping);
                all_matches.push_back({mapping, score});
            }
            return;
        }

        // 提前终止条件：匹配质量检查
        if (mapping.size() >= 3 && mapping.size() <= 6) {
            double pre_;
            double av_error = calculateNormalizedAlignmentError(pre_,pattern, target, mapping);
            if (av_error > 2) return;
        }

        // 选择下一个要匹配的模式节点
        int pattern_id;
        std::vector<int> candidates;
        
        if (depth == 0) {
            pattern_id = first_node_id;
            candidates = first_candidates;
        } else {
            pattern_id = selectNextPatternNode(candidates);
        }

        if (pattern_id == -1) return;
        //printMatchingState(pattern_id, candidates );
        // 选项2：尝试匹配候选节点
        for (int target_id : candidates) {
            if (reverse_mapping.count(target_id)) continue;

            mapping[pattern_id] = target_id;
            reverse_mapping[target_id] = pattern_id;
            depth++;
            
            matchRecursive();
            
            depth--;
            mapping.erase(pattern_id);
            reverse_mapping.erase(target_id);
        }

    }
    
    void printMatchingState(int pattern_id, const std::vector<int>& candidates) {
        std::cout << "depth: " << depth << std::endl;
        std::cout << "current mapping: ";
        for (const auto& [p, t] : mapping) {
            std::cout << p << "->" << t << ", ";
        }
        std::cout << "\nnext pattern_id: " << pattern_id << std::endl;
        std::cout << "candidates: ";
        for (int cand : candidates) {
            std::cout << cand << " ";
        }
        std::cout << std::endl;
    }   

   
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

    // 计算变换后的线段中点误差
    double evaluateAlignmentError(const LineGraph& pattern,
                                const LineGraph& target,
                                const std::unordered_map<int, int>& matches,
                                const Eigen::Matrix4d& transform,
                                std::unordered_set<int>& false_ids) {  // 注意移除了const
        double total_error = 0.0;
        int count = 0;
        Eigen::Matrix3d rotation = transform.block<3,3>(0,0);
        Eigen::Vector3d translation = transform.block<3,1>(0,3);

        for (const auto& [pattern_id, target_id] : matches) {
            const auto* pattern_node = pattern.getNode(pattern_id);
            const auto* target_node = target.getNode(target_id);
            
            if (pattern_node && target_node) {
                // 获取线段中点
                Point3D pattern_mid = calculateMid_point(pattern_node->segment);
                Point3D target_mid = calculateMid_point(target_node->segment);
                
                // 将模式图中点转为齐次坐标并应用变换
                Eigen::Vector3d pattern_homogeneous(pattern_mid.x, pattern_mid.y, pattern_mid.z);
                Eigen::Vector3d transformed_mid = rotation * pattern_homogeneous + translation;
                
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
    std::vector<int> first_candidates;
    int first_node_id = -1;


    VF2LineMatcher( LineGraph& pattern, LineGraph& target)
        : pattern(pattern), target(target),
          pattern_node_candidates(pattern.nodes.size()) {  // 直接在初始化列表初始化大小
        precomputeContexts();
        computeAllCandidates();
        selectFirstNode();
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
    double min_error_thred = 1;
    int max_error_evaluate_num = 10;
    std::unordered_map<int, int>  getBestMatch() {
        if (all_matches.empty()) return {};
        
        int best_id = -1;
        double min_error = 2.0;

        for (int i=0;i<all_matches.size();i++) {
           
            if (all_matches[i].score > min_score_thred) {
                continue;
            }

            ////投影误差判断
            unordered_set<int> false_ids;
            cout<<"match size:"<<all_matches[i].mapping.size() << "\n";
            double pre_succmatch = 0.0;

            double av_error =  calculateNormalizedAlignmentError(pre_succmatch,pattern, target, all_matches[i].mapping);
            av_error = av_error*0.5 + all_matches[i].score*0.5;

            std::cout<<"求取变化矩阵时间："<<computation_time_ms<<std::endl;
            // if (pre_succmatch < 0.5)
            // {
            //     continue;
            // }
            
            if (av_error>min_error_thred)
            {
                continue;
            }

            std::cout << "输出满足av_error匹配节点:  "  << "\n";
            for ( auto& [p, t] : all_matches[i].mapping) {
                std::cout << "  Pattern " << p << " -> Target " << t << "\n";
            }
            std::cout << "满足av_error匹配节点误差:  "  << "\n";
            std::cout << "  av_error " << av_error << "\n";
            std::cout << "  pre_succmatch " << pre_succmatch << "\n";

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
        
        // matchRecursive();
        // return;
        
        if (pattern.nodeCount() <= 12) {
            matchRecursive();
        }

        if (all_matches.empty() || pattern.nodeCount() > 12)
        {
            ROS_WARN("enter ranscan match!! ");
            
            for (int k = 0; k+max_skipped_-1 < pattern.nodeCount(); k = k+max_skipped_-1)
            {
                ///挑选跳过点
                skipped_nodes_.clear();
                for (size_t i = 0; i < max_skipped_; i++)
                {
                    auto& node = pattern.nodes[k+i];
                    if(node.segment.type == -1)
                    {
                        continue;
                    }
                    skipped_nodes_.insert(node.id);
                    std::cout<<"skip node id: "<<node.id<<std::endl;
                }
                

                //更新
                updatePatternContexts();
                computeAllCandidates();
                selectFirstNode();
                //匹配
                matchRecursive();
                if(all_matches.size()>0)
                {
                    break;
                }
            }
        }

    }
    
    Eigen::Matrix4d getBestMatchTransform() {
        if (all_matches.empty()) return {};
        // auto best_match = getBestMatch();
        if (best_match.size()==0)
        {
             return Eigen::Matrix4d::Zero(); // 返回全零矩阵
        }
        ////投影误差判断
        unordered_set<int> false_id;
        return calculateRelativeTransform(pattern, target, best_match,false_id);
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