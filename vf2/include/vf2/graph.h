#ifndef GRAPH_PROCESS_H
#define GRAPH_PROCESS_H

#include <pcl/kdtree/kdtree_flann.h>
#include <pcl/point_types.h>
#include <pcl/point_cloud.h>
#include <mutex>
#include <queue>
#include <vector>
#include <set>
#include <utility>
#include "/home/gk/线段vf2/line_small_ws/src/vf2/include/vf2/line_vf2.h"
#include "/home/gk/线段vf2/line_small_ws/src/vf2/include/ikd-Tree/ikd_Tree.h"

// 前向声明
class LineSegment;
class GlobalLineManager;
class LineGraph;

using PointVector = std::vector<PointType, Eigen::aligned_allocator<PointType>>;
typedef pcl::PointCloud<PointType> PointCloudXYZI;


// 全局变量声明
extern KD_TREE<PointType> ikdtree;
extern std::vector<LineSegment> global_segments;
extern std::queue<LineSegment> segment_queue;
extern std::mutex data_mutex;
extern std::vector<std::vector<int>> result;
extern int global_id;

// 函数声明
PointType calculateMidpoint(const LineSegment& seg);
void processSegment(LineSegment& seg, PointVector& PointToAdd);
bool isPairProcessed(int id1, int id2);
bool process_pair(PointVector& pointv);
bool processPendingSegments();

#endif // GRAPH_PROCESS_H