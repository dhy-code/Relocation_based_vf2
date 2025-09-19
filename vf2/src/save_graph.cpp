#include <fstream>
#include <visualization_msgs/Marker.h>
#include <visualization_msgs/MarkerArray.h>
#include <laser_scan/LineShowArray.h>
#include "/home/gk/线段vf2/line_small_ws/src/vf2/include/vf2/graph.h"
#include <chrono>
#include <sensor_msgs/Imu.h>

// 全局变量定义
KD_TREE<PointType> ikdtree;
std::vector<LineSegment> global_segments;
std::queue<LineSegment> segment_queue;
std::mutex data_mutex;
std::vector<std::vector<int>> result;
int global_id = 0;

std::queue<int> Deleted_id;

// 可视化参数
const double LINE_WIDTH = 0.1;
const double EDGE_WIDTH = 0.05;
const double TEXT_SIZE = 0.5;
/////////
const double CONNECTION_RADIUS_SAVE = 15.0;
// 线段连接参数
const double MIN_DISTANCE_THRESHOLD_SAVE = 0.2;
const double MIN_ANGLE_THRESHOLD_SAVE = 15.0 * M_PI/180.0;

///
const double MSG_TIMEOUT = 20.0; // 2秒无消息视为结束


LineGraph main_graph;
/////////////////////////////////////////   保存图    ///////////////////////////////////////////

// 保存图结构到二进制文件
void saveGraphToFile(const LineGraph& graph, const std::string& filename) 
{
    std::ofstream out(filename, std::ios::binary);
    if (!out) {
        ROS_ERROR("Failed to open file for writing: %s", filename.c_str());
        return;
    }

    // 保存节点数量
    size_t node_count = graph.nodes.size();
    out.write(reinterpret_cast<const char*>(&node_count), sizeof(node_count));

    // 保存节点数据
    for (const auto& node : graph.nodes) {
        out.write(reinterpret_cast<const char*>(&node.id), sizeof(node.id));
        out.write(reinterpret_cast<const char*>(&node.segment.start.x), sizeof(node.segment.start.x));
        out.write(reinterpret_cast<const char*>(&node.segment.start.y), sizeof(node.segment.start.y));
        out.write(reinterpret_cast<const char*>(&node.segment.start.z), sizeof(node.segment.start.z));
        out.write(reinterpret_cast<const char*>(&node.segment.end.x), sizeof(node.segment.end.x));
        out.write(reinterpret_cast<const char*>(&node.segment.end.y), sizeof(node.segment.end.y));
        out.write(reinterpret_cast<const char*>(&node.segment.end.z), sizeof(node.segment.end.z));
        out.write(reinterpret_cast<const char*>(&node.segment.type), sizeof(node.segment.type));
    }

    // 保存边数量
    size_t edge_count = graph.edges.size();
    out.write(reinterpret_cast<const char*>(&edge_count), sizeof(edge_count));

    // 保存边数据
    for (const auto& edge : graph.edges) {
        out.write(reinterpret_cast<const char*>(&edge.from), sizeof(edge.from));
        out.write(reinterpret_cast<const char*>(&edge.to), sizeof(edge.to));
    }

    ROS_INFO("Graph saved to %s with %zu nodes and %zu edges", 
             filename.c_str(), node_count, edge_count);
}


/////////////////////////////////////////   从txt文件加载测试案例    ///////////////////////////////////////////

// 从文本文件加载图结构
bool loadGraphFromFile(LineGraph& graph, const std::string& filename) {
    std::ifstream in(filename);
    if (!in) {
        ROS_ERROR("Failed to open file: %s", filename.c_str());
        return false;
    }

    // 读取节点数量
    size_t node_count;
    if (!(in >> node_count)) {
        ROS_ERROR("Failed to read node count from file: %s", filename.c_str());
        return false;
    }

    // 读取节点数据
    for (size_t i = 0; i < node_count; ++i) {
        int id;
        Point3D start, end;

        if (!(in >> id >> start.x >> start.y >> start.z >> end.x >> end.y >> end.z )) {
            ROS_ERROR("Failed to read node data from file: %s", filename.c_str());
            return false;
        }

        LineSegment seg(start, end);
        seg.id = id;
        graph.addNode(id, seg);
    }

    // 读取边数量
    size_t edge_count;
    if (!(in >> edge_count)) {
        ROS_ERROR("Failed to read edge count from file: %s", filename.c_str());
        return false;
    }

    // 读取边数据
    for (size_t i = 0; i < edge_count; ++i) {
        int from, to;
        if (!(in >> from >> to)) {
            ROS_ERROR("Failed to read edge data from file: %s", filename.c_str());
            return false;
        }
        graph.addEdge(from, to);
    }

    ROS_INFO("Loaded graph with %zu nodes and %zu edges", 
             graph.nodes.size(), graph.edges.size());
    return true;
}

// 计算线段中点
PointType calculateMidpoint(const LineSegment& seg) {
    PointType p;
    p.x = (seg.start.x + seg.end.x) / 2;
    p.y = (seg.start.y + seg.end.y) / 2;
    p.z = (seg.start.z + seg.end.z) / 2;
    return p;
}


/////////////////////////////////////////   收集线段    ///////////////////////////////////////////
/////重力修正
Eigen::Quaternionf rotation_quaternion_grav;
Eigen::Vector3f grav_world(0,0,0);
float rotation_angle_x;
float rotation_angle_y;

std::queue<LineSegment> front_segment_queue;

// 回调函数：收集线段数据
void segmentCallback(const laser_scan::LineShowArray::ConstPtr& msg) {
    std::lock_guard<std::mutex> lock(data_mutex);
    ROS_INFO("Received %lu lines", msg->Lines.size());

    for (const auto& line_msg : msg->Lines) {
        
        Point3D start(line_msg.corner1[0], line_msg.corner1[1], line_msg.corner1[2]);
        Point3D end(line_msg.corner2[0], line_msg.corner2[1], line_msg.corner2[2]);
        // segment_queue.emplace(start, end, line_msg.flag ? 1 : 0);
        LineSegment seg(start, end, 0);
        if(line_msg.flag == true) seg.need_extern = true; //是否需要扩展

        Eigen::Vector3f normal_vec(0,0,1);
        Eigen::Vector3f rot_normal_vec = rotation_quaternion_grav.inverse() * normal_vec;
        Point3D rot_Normal(rot_normal_vec.x(),rot_normal_vec.y(),rot_normal_vec.z());
        double cosproj = dot(rot_Normal,seg.direction);
        
        ///横线段或者直线段
        if (std::fabs(cosproj) < 0.5) { 
            seg.type = 1;
        } else{
            PointType mid = calculateMidpoint(seg);
            std::cout<<"midpoint: "<<mid.x<<" "<<mid.y<<" "<<mid.z<<std::endl;
            seg.type = 0;
        }
        segment_queue.emplace(seg);   ////所有横线段类型设置为1；
        
        
    }
}

std::deque<sensor_msgs::Imu::Ptr> IMU;
int imu_num =10;
void imu_segmentCallback(const sensor_msgs::Imu::ConstPtr &msg_in) 
{
    sensor_msgs::Imu::Ptr msg(new sensor_msgs::Imu(*msg_in));
    IMU.push_back(msg);
}

Eigen::Quaternionf get_gravity_align_rotation(Eigen::Vector3f &grav_world) 
{
    if (grav_world.z() < 0) {
        grav_world = -grav_world;
    }
        // 1. 检查零向量
    if (grav_world.norm() < 1e-6) {
        return Eigen::Quaternionf::Identity();
    }
    grav_world.normalize();
    // 2. 目标重力方向（Z轴）
    Eigen::Vector3f target_gravity(0, 0, 1);
    // 3. 使用 Eigen 内置函数计算旋转
    return Eigen::Quaternionf::FromTwoVectors(grav_world, target_gravity);

}


/////////////////////////////////////////   线段处理方法具体实现    ///////////////////////////////////////////

// 处理新线段
void processSegment(LineSegment& seg, PointVector& PointToAdd) {
    PointType mid = calculateMidpoint(seg);
    mid.intensity = global_id;
    PointToAdd.push_back(mid);

    seg.id = global_id;
    global_segments.push_back(seg);

    PointVector single_point = {mid}; // 包装成点向量
    if (ikdtree.Root_Node == nullptr) {
        ikdtree.Build(single_point);
    } else {
        ikdtree.Add_Points(single_point, false);
    }

    global_id++;
}

// 处理几何，防止重复加入点对
std::set<std::pair<int, int>> processedPairs;
bool isPairProcessed(int id1, int id2) {
    return processedPairs.find(std::make_pair(id1, id2)) != processedPairs.end();
}

// 产生连接关系
bool process_pair(PointVector& pointv) {
    for (size_t i = 0; i < pointv.size(); i++) {
        PointVector radius_points;
        ikdtree.Radius_Search(pointv[i], CONNECTION_RADIUS_SAVE, radius_points);
        
        if (radius_points.size() > 1) {
            for (size_t j = 0; j < radius_points.size(); j++) {
                if (pointv[i].x == radius_points[j].x && 
                    pointv[i].y == radius_points[j].y && 
                    pointv[i].z == radius_points[j].z) {
                    continue;
                }

                int id1 = static_cast<int>(pointv[i].intensity);
                int id2 = static_cast<int>(radius_points[j].intensity);
                if (id1 > id2) std::swap(id1, id2);
                if (!isPairProcessed(id1, id2)) {
                    const auto& seg1 = global_segments[id1];
                    const auto& seg2 = global_segments[id2];

                    PointType mid1 = calculateMidpoint(seg1);
                    PointType mid2 = calculateMidpoint(seg2);

                    double dis = std::sqrt((mid1.x-mid2.x)*(mid1.x-mid2.x)+(mid1.y-mid2.y)*(mid1.y-mid2.y)+(mid1.z-mid2.z)*(mid1.z-mid2.z));
                    double angle = seg1.angleWith(seg2);
                    
                    if (dis > MIN_DISTANCE_THRESHOLD_SAVE ) {
                        result.push_back({id1, id2});
                        processedPairs.insert(std::make_pair(id1, id2));
                    }
                }
            }
        }
    }
    return true;
}

// 主处理函数
GlobalLineManager glmanager;
bool processPendingSegments() {
    std::queue<LineSegment> processing_queue;
    std::vector<LineSegment> cur_segments;
    {
        std::lock_guard<std::mutex> lock(data_mutex);
        if (segment_queue.empty()) {
            return false;
        }
        processing_queue.swap(segment_queue);
    }
    PointVector PointToAdd;
    PointToAdd.reserve(processing_queue.size());

    while (!processing_queue.empty()) {
        LineSegment seg = processing_queue.front();
        processing_queue.pop();
        //////// 过滤过短的线段
        if (seg.length < 0.4 || (seg.length < 1 && seg.type == 0)) { 
            continue;
        }
        //////////
        cur_segments.push_back(seg);
    }

    glmanager.processSubmap(cur_segments);
    std::vector<LineSegment> merge_seg = glmanager.getremoved_segments();

    if (merge_seg.empty()) {
        ROS_WARN("No segments after merging");
        return false;
    }
    for (auto& seg : cur_segments) {
        PointType mid = calculateMidpoint(seg);
        if (ikdtree.Root_Node != nullptr) {
            PointVector Nearest_Points;
            int k_nearest =2;
            vector<float> pointSearchSqDis(k_nearest);
            ikdtree.Nearest_Search(mid, k_nearest, Nearest_Points, pointSearchSqDis);
            
            bool skip = false;
            for (size_t i = 0; i < k_nearest; i++) {
                int id = static_cast<int>(Nearest_Points[i].intensity);
                if (id >= global_segments.size()) continue;
                
                const LineSegment& near_seg = global_segments[id];
                double angle = seg.angleWith(near_seg);

                Point3D p1(mid.x , mid.y , mid.z);
                double disline_topoint = near_seg.LinedistanceToPoint(p1);

                if (disline_topoint < 0.2 && angle < MIN_ANGLE_THRESHOLD_SAVE ) {
                    if (seg.length>near_seg.length+0.1)
                    {
                        PointVector single_point = {Nearest_Points[i]}; // 包装成点向量
                        ikdtree.Delete_Points(single_point);
                        global_segments[id].type = -1; ///标记删除
                        Deleted_id.push(id);
                    }else{
                        skip = true;
                    }
                    break;
                }
            }
            if (skip) continue;
        }
        processSegment(seg, PointToAdd);
    }

    if (PointToAdd.empty()) {
        return false;
    }
    return process_pair(PointToAdd);
}


/////////////////////////////////////////   可视化部分    ///////////////////////////////////////////
// 可视化完整图结构（包含所有历史节点和边）
void visualizeCompleteGraph(const LineGraph& graph, ros::Publisher& marker_pub) {
    visualization_msgs::MarkerArray marker_array;
    
    // 可视化节点 (线段)
    visualization_msgs::Marker line_marker;
    line_marker.header.frame_id = "camera_init";
    line_marker.header.stamp = ros::Time::now();
    line_marker.ns = "graph_lines";
    line_marker.action = visualization_msgs::Marker::ADD;
    line_marker.pose.orientation.w = 1.0;
    line_marker.id = 0;
    line_marker.type = visualization_msgs::Marker::LINE_LIST;
    line_marker.scale.x = LINE_WIDTH;
    line_marker.color.r = 1.0;
    line_marker.color.a = 1.0;

    // 添加所有节点
    for (const auto& node : graph.nodes) {
        if(node.segment.type == -1) continue;
        geometry_msgs::Point p1, p2;
        p1.x = node.segment.start.x;
        p1.y = node.segment.start.y;
        p1.z = node.segment.start.z;
        p2.x = node.segment.end.x;
        p2.y = node.segment.end.y;
        p2.z = node.segment.end.z;
        
        line_marker.points.push_back(p1);
        line_marker.points.push_back(p2);
    }
    marker_array.markers.push_back(line_marker);

    // 可视化节点ID
    visualization_msgs::Marker text_marker;
    text_marker.header.frame_id = "camera_init";
    text_marker.header.stamp = ros::Time::now();
    text_marker.ns = "graph_ids";
    text_marker.action = visualization_msgs::Marker::ADD;
    text_marker.pose.orientation.w = 1.0;
    text_marker.id = 1;
    text_marker.type = visualization_msgs::Marker::TEXT_VIEW_FACING;
    text_marker.scale.z = TEXT_SIZE;
    text_marker.color.r = 1.0;
    text_marker.color.g = 1.0;
    text_marker.color.b = 1.0;
    text_marker.color.a = 1.0;

    for (size_t i = 0; i < graph.nodes.size(); i++) {
        const auto& node = graph.nodes[i];
        if(node.segment.type == -1) continue;
        text_marker.id = 1000 + i; // 确保ID唯一
        text_marker.text = std::to_string(node.id);
        text_marker.pose.position.x = (node.segment.start.x + node.segment.end.x)/2;
        text_marker.pose.position.y = (node.segment.start.y + node.segment.end.y)/2;
        text_marker.pose.position.z = (node.segment.start.z + node.segment.end.z)/2 + 1.0;
        marker_array.markers.push_back(text_marker);
    }

    // 可视化所有边
    visualization_msgs::Marker edge_marker;
    edge_marker.header.frame_id = "camera_init";
    edge_marker.header.stamp = ros::Time::now();
    edge_marker.ns = "graph_edges";
    edge_marker.action = visualization_msgs::Marker::ADD;
    edge_marker.pose.orientation.w = 1.0;
    edge_marker.id = 2000;
    edge_marker.type = visualization_msgs::Marker::LINE_LIST;
    edge_marker.scale.x = EDGE_WIDTH;
    edge_marker.color.r = 0.5;
    edge_marker.color.g = 0.5;
    edge_marker.color.b = 0.5;
    edge_marker.color.a = 1.0;

    for (const auto& edge : graph.edges) {
        const auto& node1 = graph.nodes[edge.from];
        const auto& node2 = graph.nodes[edge.to];
        
        geometry_msgs::Point p1, p2;
        p1.x = (node1.segment.start.x + node1.segment.end.x)/2;
        p1.y = (node1.segment.start.y + node1.segment.end.y)/2;
        p1.z = (node1.segment.start.z + node1.segment.end.z)/2;
        p2.x = (node2.segment.start.x + node2.segment.end.x)/2;
        p2.y = (node2.segment.start.y + node2.segment.end.y)/2;
        p2.z = (node2.segment.start.z + node2.segment.end.z)/2;
        
        edge_marker.points.push_back(p1);
        edge_marker.points.push_back(p2);
    }
    marker_array.markers.push_back(edge_marker);

    // 发布可视化消息
    marker_pub.publish(marker_array);
}

////////////////////////////////结束后处理剩余线段//////////////////////
// 检查消息超时的函数

void process_rem_segments() {

    std::vector<LineSegment> remaining_seg = glmanager.getGlobalSegments();
    if (remaining_seg.empty()) {
        ROS_WARN("No remaining segments to process");
        return;
    }
    
    PointVector PointToAdd;
    for (auto& seg : remaining_seg) {
        PointType mid = calculateMidpoint(seg);
        if (ikdtree.Root_Node != nullptr) {
            PointVector Nearest_Points;
            int k_nearest = 3;
            vector<float> pointSearchSqDis(k_nearest);
            ikdtree.Nearest_Search(mid, k_nearest, Nearest_Points, pointSearchSqDis);
            
            bool skip = false;
            for (size_t i = 0; i < k_nearest; i++) {
                int id = static_cast<int>(Nearest_Points[i].intensity);
                if (id >= global_segments.size()) continue;
                
                const LineSegment& near_seg = global_segments[id];
                double angle = seg.angleWith(near_seg);
                ////计算线段之间的直线距离
                Point3D p1(mid.x , mid.y , mid.z);
                double disline_topoint = near_seg.LinedistanceToPoint(p1);

                if (disline_topoint < 0.2 && angle < MIN_ANGLE_THRESHOLD_SAVE ) {
                    if (seg.length>near_seg.length+0.2)
                    {
                        PointVector single_point = {Nearest_Points[i]}; // 包装成点向量
                        ikdtree.Delete_Points(single_point);
                        global_segments[id].type = -1; ///标记删除
                        Deleted_id.push(id);
                    }else{
                        skip = true;
                    }
                    //skip = true;
                    break;
                }
            }
            if (skip) continue;

        }
        processSegment(seg, PointToAdd);

    }

    if (!PointToAdd.empty()) {
        process_pair(PointToAdd);
    }
    
}



int main(int argc, char** argv) {
    ros::init(argc, argv, "line_graph_processor");
    ros::NodeHandle nh;

    int joined_node_size = 0;
    int joined_edge_size = 0;

    // 订阅线段数据
    ros::Subscriber sub = nh.subscribe("/Lines_registered", 100, segmentCallback);
    ros::Subscriber sub_imu = nh.subscribe("/livox/imu", 100, imu_segmentCallback);
    ros::Publisher marker_pub = nh.advertise<visualization_msgs::MarkerArray>("/vf2_graph_visualization", 10);
    
    ros::Rate rate(2);
    int fail_process =0;
    while (ros::ok()) {
        ros::spinOnce();
        
        if(IMU.size() < imu_num)
        {
           continue;
        }else{
            // 初始化累加器
            geometry_msgs::Vector3 linear_acc_sum;
            geometry_msgs::Vector3 angular_vel_sum;
            int nums_imu = 0;
            while (!IMU.empty())
            {
                auto imu = IMU.back();
                IMU.pop_back();

                linear_acc_sum.x += imu->linear_acceleration.x;
                linear_acc_sum.y += imu->linear_acceleration.y;
                linear_acc_sum.z += imu->linear_acceleration.z;
                nums_imu++;
            }
            grav_world.x() = linear_acc_sum.x / nums_imu;
            grav_world.y() = linear_acc_sum.y / nums_imu;
            grav_world.z() = linear_acc_sum.z / nums_imu;
            rotation_quaternion_grav = get_gravity_align_rotation(grav_world);
            //std::cout<<" x: "<<grav_world.x()<<" y: "<<grav_world.y()<<" z: " <<grav_world.z()<<std::endl;        
        }
        

        if (!processPendingSegments() ) {
            fail_process++;
            rate.sleep();
            continue;
        }

        
        if(fail_process>10)
        {
            process_rem_segments();
            fail_process = 0;
        }

        // 添加新节点
        while (joined_node_size < global_segments.size()) {            
            const auto& seg = global_segments[joined_node_size];
            main_graph.addNode(joined_node_size, seg);
            joined_node_size++;
        }

        // 添加新边
        while (joined_edge_size < result.size()) {            
            const auto& r = result[joined_edge_size];
            if (r[0] < main_graph.nodes.size() && r[1] < main_graph.nodes.size()) {
                main_graph.addEdge(r[0], r[1]);
            }
            joined_edge_size++;
        }
        
        //处理删除节点
        while (!Deleted_id.empty())
        {
            int cur_id = Deleted_id.front();
            Deleted_id.pop();
            main_graph.deleteNode(cur_id);
            std::cout<<"deleteNode:  "<<cur_id<<std::endl;
        }

        // 可视化
        visualizeCompleteGraph(main_graph, marker_pub);
        ROS_INFO("Graph now has %zu nodes and %zu edges",
                 main_graph.nodes.size(), main_graph.edges.size());

        rate.sleep();
    }
    saveGraphToFile(main_graph, "/home/gk/线段vf2/line_small_ws/src/vf2/gragh.bin");
    std::cout<<"save gragh success!"<<std::endl;
    return 0;
}