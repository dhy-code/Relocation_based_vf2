#pragma once
#include <iostream>
#include <ros/ros.h>
#include <vector>
#include <unordered_map>
#include <unordered_set>
#include <algorithm>
#include <cmath>
#include <random>
#include <Eigen/Dense>
#include <Eigen/SVD>
#include <Eigen/Geometry>
#include "../ikd-Tree/ikd_Tree.h"
#include "line_vf2_new.h"

using namespace std;

class RANSACLineMatcher {
private:
    const LineGraph& pattern;   // 子图/模式图
    const LineGraph& target;    // 大图/目标图
    KD_TREE<pcl::PointXYZ>::Ptr target_kdtree;  // 存储目标图线段中点的kdtree
    
    // 匹配参数
    struct MatchParams {
        int ransac_iterations = 3;     // RANSAC迭代次数
        int min_points = 5;            // 最小匹配点数
        double radius = 0.5;           // 邻近点搜索半径
        double inlier_threshold = 0.3; // 内点阈值
    } params;

    // 将LineSegment的中点转换为PCL点
    pcl::PointXYZ toPointXYZ(const Point3D& p) const {
        return pcl::PointXYZ(p.x, p.y, p.z);
    }

    // 计算线段中点
    pcl::PointXYZ getMidPoint(const LineSegment& seg) const {
        Point3D mid = calculateMid_point(seg);
        return toPointXYZ(mid);
    }

    // 构建目标图的kdtree
    void buildTargetKDTree() {
        target_kdtree = std::make_shared<KD_TREE<pcl::PointXYZ>>();
        std::vector<pcl::PointXYZ> points;
        
        // 收集所有目标图线段的中点
        for (const auto& node : target.nodes) {
            if (node.segment.type != -1) {  // 跳过无效节点
                points.push_back(getMidPoint(node.segment));
            }
        }
        
        // 构建kdtree
        target_kdtree->Build(points);
    }

    // 随机选择n个线段
    vector<int> selectRandomSegments(int n) {
        vector<int> valid_indices;
        for (size_t i = 0; i < pattern.nodes.size(); ++i) {
            if (pattern.nodes[i].segment.type != -1) {
                valid_indices.push_back(i);
            }
        }
        
        if (valid_indices.size() < n) {
            return valid_indices;
        }

        // 随机打乱并选择前n个
        std::random_device rd;
        std::mt19937 gen(rd());
        std::shuffle(valid_indices.begin(), valid_indices.end(), gen);
        return vector<int>(valid_indices.begin(), valid_indices.begin() + n);
    }

    // 评估变换矩阵的质量
    double evaluateTransform(const Eigen::Matrix4d& transform, vector<bool>& inliers) {
        inliers.resize(pattern.nodes.size(), false);
        int inlier_count = 0;

        for (size_t i = 0; i < pattern.nodes.size(); ++i) {
            if (pattern.nodes[i].segment.type == -1) continue;

            // 获取模式图线段的中点并转换
            Point3D pattern_mid = calculateMid_point(pattern.nodes[i].segment);
            Eigen::Vector4d pattern_point(pattern_mid.x, pattern_mid.y, pattern_mid.z, 1.0);
            Eigen::Vector4d transformed = transform * pattern_point;
            
            // 在目标图中搜索最近点
            pcl::PointXYZ search_point(transformed[0], transformed[1], transformed[2]);
            vector<pcl::PointXYZ> nearest_points;
            vector<float> distances;
            target_kdtree->Nearest_Search(search_point, 1, nearest_points, distances);

            if (!nearest_points.empty() && distances[0] < params.inlier_threshold) {
                inliers[i] = true;
                inlier_count++;
            }
        }

        return static_cast<double>(inlier_count) / pattern.nodes.size();
    }

public:
    RANSACLineMatcher(const LineGraph& pattern_graph, const LineGraph& target_graph) 
        : pattern(pattern_graph), target(target_graph) {
        buildTargetKDTree();
    }

    // 设置匹配参数
    void setParams(int ransac_iters, int min_pts, double search_radius, double inlier_thresh) {
        params.ransac_iterations = ransac_iters;
        params.min_points = min_pts;
        params.radius = search_radius;
        params.inlier_threshold = inlier_thresh;
    }

    // 执行RANSAC匹配
    std::pair<Eigen::Matrix4d, vector<bool>> match() {
        Eigen::Matrix4d best_transform = Eigen::Matrix4d::Identity();
        vector<bool> best_inliers;
        double best_score = 0;

        // 如果模式图节点数小于最小要求，直接返回
        int valid_pattern_nodes = 0;
        for (const auto& node : pattern.nodes) {
            if (node.segment.type != -1) valid_pattern_nodes++;
        }
        if (valid_pattern_nodes < params.min_points) {
            return {best_transform, vector<bool>(pattern.nodes.size(), false)};
        }

        // RANSAC迭代
        for (int iter = 0; iter < params.ransac_iterations; ++iter) {
            // 随机选择最小点集
            vector<int> sample_indices = selectRandomSegments(params.min_points);
            if (sample_indices.size() < params.min_points) continue;

            // 构建用于计算变换的点集
            vector<Point3D> pattern_points, target_points;
            vector<Point3D> pattern_dirs, target_dirs;
            unordered_set<int> false_ids;  // 用于存储错误匹配的ID

            // 为选中的点找到最近邻
            for (int idx : sample_indices) {
                Point3D pattern_mid = calculateMid_point(pattern.nodes[idx].segment);
                pcl::PointXYZ search_point = toPointXYZ(pattern_mid);
                
                vector<pcl::PointXYZ> nearest_points;
                vector<float> distances;
                target_kdtree->Nearest_Search(search_point, 1, nearest_points, distances);

                if (!nearest_points.empty() && distances[0] < params.radius) {
                    pattern_points.push_back(pattern_mid);
                    Point3D target_point(nearest_points[0].x, nearest_points[0].y, nearest_points[0].z);
                    target_points.push_back(target_point);
                    
                    // 添加方向信息
                    pattern_dirs.push_back(pattern.nodes[idx].segment.direction);
                    // 找到对应的目标图线段
                    for (const auto& target_node : target.nodes) {
                        Point3D target_mid = calculateMid_point(target_node.segment);
                        if (std::abs(target_mid.x - nearest_points[0].x) < 1e-6 &&
                            std::abs(target_mid.y - nearest_points[0].y) < 1e-6 &&
                            std::abs(target_mid.z - nearest_points[0].z) < 1e-6) {
                            target_dirs.push_back(target_node.segment.direction);
                            break;
                        }
                    }
                }
            }

            if (pattern_points.size() < params.min_points) continue;

            // 计算变换矩阵
            unordered_map<int, int> temp_matches;
            for (size_t i = 0; i < pattern_points.size(); ++i) {
                temp_matches[i] = i;  // 临时匹配关系
            }
            Eigen::Matrix4d transform = calculateRelativeTransform(pattern, target, temp_matches, false_ids);

            // 评估变换质量
            vector<bool> inliers;
            double score = evaluateTransform(transform, inliers);

            // 更新最佳结果
            if (score > best_score) {
                best_score = score;
                best_transform = transform;
                best_inliers = inliers;
            }
        }

        return {best_transform, best_inliers};
    }

    // 应用最佳变换并返回匹配结果
    std::unordered_map<int, int> getMatches(const Eigen::Matrix4d& transform) {
        std::unordered_map<int, int> matches;
        
        for (size_t i = 0; i < pattern.nodes.size(); ++i) {
            if (pattern.nodes[i].segment.type == -1) continue;

            // 转换模式图线段中点
            Point3D pattern_mid = calculateMid_point(pattern.nodes[i].segment);
            Eigen::Vector4d pattern_point(pattern_mid.x, pattern_mid.y, pattern_mid.z, 1.0);
            Eigen::Vector4d transformed = transform * pattern_point;
            
            // 在目标图中搜索最近点
            pcl::PointXYZ search_point(transformed[0], transformed[1], transformed[2]);
            vector<pcl::PointXYZ> nearest_points;
            vector<float> distances;
            target_kdtree->Nearest_Search(search_point, 1, nearest_points, distances);

            if (!nearest_points.empty() && distances[0] < params.inlier_threshold) {
                // 找到对应的目标图线段索引
                for (size_t j = 0; j < target.nodes.size(); ++j) {
                    Point3D target_mid = calculateMid_point(target.nodes[j].segment);
                    if (std::abs(target_mid.x - nearest_points[0].x) < 1e-6 &&
                        std::abs(target_mid.y - nearest_points[0].y) < 1e-6 &&
                        std::abs(target_mid.z - nearest_points[0].z) < 1e-6) {
                        matches[i] = j;
                        break;
                    }
                }
            }
        }

        return matches;
    }
};