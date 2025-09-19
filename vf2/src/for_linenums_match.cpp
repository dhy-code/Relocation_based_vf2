#include "/home/gk/线段vf2/line_small_ws/src/vf2/include/vf2/graph_new_for_linenums.h"
#include <fstream>
#include <visualization_msgs/Marker.h>
#include <visualization_msgs/MarkerArray.h>
#include <laser_scan/LineShowArray.h>
#include <chrono>
#include <sensor_msgs/Imu.h>

const int MAIN_GRAPH_OFFSET = 10;
const double LINE_ANGLE_THRESHOLD = 0.86;
const double CONNECTION_RADIUS_LOAD = 14.0;

int line_num;
// 线段连接参数
const double MIN_ANGLE_THRESHOLD_EDGE = 15.0 * M_PI/180.0;
const double MIN_DISTANCE_THRESHOLD_LOAD = 0.3;

// 全局变量定义
std::deque<LineSegment> segment_queue;
std::vector<LineSegment> cur_segments;
KD_TREE<PointType> ikdtree;

std::mutex data_mutex;
std::vector<std::vector<int>> result;

// 可视化参数
const double LINE_WIDTH = 0.1;
const double EDGE_WIDTH = 0.05;
const double TEXT_SIZE = 0.5;
/////////

std::chrono::time_point<std::chrono::steady_clock> last_msg_time ;
const double MSG_TIMEOUT = 10.0; // 10秒无消息视为结束


/////重力修正
Eigen::Quaternionf rotation_quaternion_grav;
Eigen::Vector3f grav_world;
float rotation_angle_x;
float rotation_angle_y;

std::deque<sensor_msgs::Imu::Ptr> IMU;
int imu_num =10;
void imu_segmentCallback(const sensor_msgs::Imu::ConstPtr &msg_in) 
{
    std::lock_guard<std::mutex> lock(data_mutex);
    if (IMU.size() >= imu_num * 2) {  // 限制队列大小
        IMU.pop_front();  // 丢弃旧数据
    }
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

// 计算线段中点
PointType calculateMidpoint(const LineSegment& seg) {
    PointType p;
    p.x = (seg.start.x + seg.end.x) / 2;
    p.y = (seg.start.y + seg.end.y) / 2;
    p.z = (seg.start.z + seg.end.z) / 2;
    return p;
}


// 处理几何，防止重复加入点对
// std::set<std::pair<int, int>> processedPairs;
bool isPairProcessed(int id1, int id2, std::set<std::pair<int, int>>& processedPairs) {
    return processedPairs.find(std::make_pair(id1, id2)) != processedPairs.end();
}

KD_TREE<PointType> ikdtree_cur;
// 产生连接关系
bool process_pair() {
    if (cur_segments.size()==0)
    {
        return false;
    }
    
    PointVector PointToAdd;
    PointToAdd.reserve(cur_segments.size());
    for (int i = 0; i < cur_segments.size(); i++)
    {
        PointType mid = calculateMidpoint(cur_segments[i]);
        mid.intensity = i;
        PointToAdd.push_back(mid);
    }

    if (ikdtree_cur.Root_Node == nullptr) {
        ikdtree_cur.Build(PointToAdd);
    }else{
        ikdtree_cur.Add_Points(PointToAdd, false);
    }
    std::set<std::pair<int, int>> processedPairs_cur;
    for (size_t i = 0; i < PointToAdd.size(); i++) {
        PointVector radius_points;
        ikdtree_cur.Radius_Search(PointToAdd[i], CONNECTION_RADIUS_LOAD, radius_points);
        
        if (radius_points.size() > 1) {
            for (size_t j = 0; j < radius_points.size(); j++) {
                if (PointToAdd[i].x == radius_points[j].x && 
                    PointToAdd[i].y == radius_points[j].y && 
                    PointToAdd[i].z == radius_points[j].z) {
                    continue;
                }

                int id1 = static_cast<int>(PointToAdd[i].intensity);
                int id2 = static_cast<int>(radius_points[j].intensity);
                if (id1 > id2) std::swap(id1, id2);
                if (!isPairProcessed(id1, id2,processedPairs_cur)) {
                    const auto& seg1 = cur_segments[id1];
                    const auto& seg2 = cur_segments[id2];

                    PointType mid1 = calculateMidpoint(seg1);
                    PointType mid2 = calculateMidpoint(seg2);

                    double dis = std::sqrt((mid1.x-mid2.x)*(mid1.x-mid2.x)+(mid1.y-mid2.y)*(mid1.y-mid2.y)+(mid1.z-mid2.z)*(mid1.z-mid2.z));
                    double angle = seg1.angleWith(seg2);
                    
                    if (dis > MIN_DISTANCE_THRESHOLD_LOAD ) {
                        result.push_back({id1, id2});
                        processedPairs_cur.insert(std::make_pair(id1, id2));
                    }
                }
            }
        }

    }
    
    if (result.size()==0)
    {
        std::cout<<"no edges!!! "<<std::endl;
        return false;
    }
    return true;
}

bool success_flag = false;
int front_segsize = 0;
// 主处理函数
bool processPendingSegments() {
    std::lock_guard<std::mutex> lock(data_mutex);  // 确保线程安全
    if (success_flag && front_segsize == segment_queue.size())
    {
        return false;
    }
    
    if (segment_queue.size()>=line_num)
    {
        int cur_size =0;
        while (!segment_queue.empty()) {
            LineSegment seg = segment_queue.front();
            segment_queue.pop_front();  
            //////// 过滤过短的线段
            if (seg.length < 0.4 || (seg.length < 1.2 && seg.type == 0) || seg.type == 1) { 
                continue;
            }
            cur_segments.push_back(seg);
            cur_size++;
            if (cur_segments.size()>=line_num)
            {
                break;
            }
        }

    }else{
        return false;
    }

    if (cur_segments.size()<line_num)
    {
        return false;
    }
    
    

    for (size_t i = 0; i < cur_segments.size(); i++)
    {
        for (size_t j = i+1; j < cur_segments.size(); j++)
        {
            double dis = cur_segments[i].distanceToLineSegment_frommid(cur_segments[j]);
            double angle = cur_segments[i].angleWith(cur_segments[j]);
            if ((dis < 0.3 && angle < MIN_ANGLE_THRESHOLD_EDGE) )
            {
                if (cur_segments[i].length > cur_segments[j].length) {
                    cur_segments.erase(cur_segments.begin() + j);
                } else {
                    cur_segments.erase(cur_segments.begin() + i);
                    j--;
                }
            } 
        }
        
    }

   return process_pair();
    
    
}


/////////////////////////////////////////   加载大图    ///////////////////////////////////////////

// 从二进制文件加载图结构
bool loadGraphFromFile(LineGraph& graph, const std::string& filename) {
    std::ifstream in(filename, std::ios::binary);
    if (!in) {
        ROS_ERROR("Failed to open file: %s", filename.c_str());
        return false;
    }

    // 读取节点数量
    size_t node_count;
    in.read(reinterpret_cast<char*>(&node_count), sizeof(node_count));

    // 读取节点数据
    for (size_t i = 0; i < node_count; ++i) {
        int id;
        Point3D start, end;
        int type;
        
        in.read(reinterpret_cast<char*>(&id), sizeof(id));
        in.read(reinterpret_cast<char*>(&start.x), sizeof(start.x));
        in.read(reinterpret_cast<char*>(&start.y), sizeof(start.y));
        in.read(reinterpret_cast<char*>(&start.z), sizeof(start.z));
        in.read(reinterpret_cast<char*>(&end.x), sizeof(end.x));
        in.read(reinterpret_cast<char*>(&end.y), sizeof(end.y));
        in.read(reinterpret_cast<char*>(&end.z), sizeof(end.z));
        in.read(reinterpret_cast<char*>(&type), sizeof(type));
        
        // start.x+=2;
        // end.x+=2;
        
        LineSegment seg(start, end, type);
        seg.id = id;
        graph.addNode(id, seg);
    }

    // 读取边数量
    size_t edge_count;
    in.read(reinterpret_cast<char*>(&edge_count), sizeof(edge_count));

    // 读取边数据
    for (size_t i = 0; i < edge_count; ++i) {
        int from, to;
        in.read(reinterpret_cast<char*>(&from), sizeof(from));
        in.read(reinterpret_cast<char*>(&to), sizeof(to));
        graph.addEdge(from, to);
    }

    ROS_INFO("Loaded graph with %zu nodes and %zu edges", 
             graph.nodes.size(), graph.edges.size());
    return true;
}

// 从文本文件加载图结构
bool loadGraphFromTXT(LineGraph& graph, const std::string& filename) {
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


/////////////////////////////////////////   累积小图    ///////////////////////////////////////////

// 回调函数：收集线段数据
void segmentCallback(const laser_scan::LineShowArray::ConstPtr& msg) {
    std::lock_guard<std::mutex> lock(data_mutex);
    last_msg_time = std::chrono::steady_clock::now(); // 更新最后消息时间
    
    ROS_INFO("Received %lu lines", msg->Lines.size());
    
    for (const auto& line_msg : msg->Lines) {
        if (line_msg.corner1.size() < 3 || line_msg.corner2.size() < 3) {
            ROS_WARN("Invalid line message received");
            continue;
        }

        Point3D start(line_msg.corner1[0], line_msg.corner1[1], line_msg.corner1[2]);
        Point3D end(line_msg.corner2[0], line_msg.corner2[1], line_msg.corner2[2]);
        // segment_queue.emplace(start, end, line_msg.flag ? 1 : 0);
        LineSegment seg(start, end, 0);
        Eigen::Vector3f normal_vec(0,0,1);
        //std::cout<<"seg.directionx: "<<seg.direction.x<<" seg.directiony: "<<seg.direction.y<<" seg.directionz: "<<seg.direction.z<<std::endl;
        
        Eigen::Vector3f rot_normal_vec = rotation_quaternion_grav.inverse() * normal_vec;
        Point3D rot_Normal(rot_normal_vec.x(),rot_normal_vec.y(),rot_normal_vec.z());

        //std::cout<<"x: "<<rot_Normal.x<<" y: "<<rot_Normal.y <<" z: "<<rot_Normal.z<<std::endl;
        double cosproj = dot(rot_Normal,seg.direction);


        if (std::fabs(cosproj) < 0.5) { 
            seg.type = 1; //横着的线段
        } else{
            seg.type = 0; //竖的线段
        }
        segment_queue.push_front(seg);   ////所有横线段类型设置为1；
    }
    
}

/////////////////////////////////////////   可视化部分    ///////////////////////////////////////////
// 可视化图结构
void visualizeGraph(const LineGraph& graph, visualization_msgs::MarkerArray& marker_array, 
                   double x_offset, const std::string& ns, std_msgs::ColorRGBA color) {
    // 可视化节点 (线段)
    visualization_msgs::Marker line_marker;
    line_marker.header.frame_id = "camera_init";
    line_marker.header.stamp = ros::Time::now();
    line_marker.ns = ns + "_lines";
    line_marker.action = visualization_msgs::Marker::ADD;
    line_marker.pose.orientation.w = 1.0;
    line_marker.id = 0;
    line_marker.type = visualization_msgs::Marker::LINE_LIST;
    line_marker.scale.x = 0.1; // 线宽
    line_marker.color = color;

    for (const auto& node : graph.nodes) {
        if(node.segment.type == -1) continue;
        geometry_msgs::Point p1, p2;
        p1.x = node.segment.start.x ;
        p1.y = node.segment.start.y+x_offset;
        p1.z = node.segment.start.z;
        p2.x = node.segment.end.x ;
        p2.y = node.segment.end.y+x_offset;
        p2.z = node.segment.end.z;
        
        line_marker.points.push_back(p1);
        line_marker.points.push_back(p2);
    }
    marker_array.markers.push_back(line_marker);

    // 可视化节点ID
    visualization_msgs::Marker text_marker;
    text_marker.header.frame_id = "camera_init";
    text_marker.header.stamp = ros::Time::now();
    text_marker.ns = ns + "_ids";
    text_marker.action = visualization_msgs::Marker::ADD;
    text_marker.pose.orientation.w = 1.0;
    text_marker.id = 1;
    text_marker.type = visualization_msgs::Marker::TEXT_VIEW_FACING;
    text_marker.scale.z = 0.5; // 文字大小
    text_marker.color.r = 1.0;
    text_marker.color.g = 1.0;
    text_marker.color.b = 1.0;
    text_marker.color.a = 1.0;

    for (const auto& node : graph.nodes) {
        if(node.segment.type == -1) continue;
        text_marker.id++;
        text_marker.text = std::to_string(node.id);
        text_marker.pose.position.x = (node.segment.start.x + node.segment.end.x)/2 ;
        text_marker.pose.position.y = (node.segment.start.y + node.segment.end.y)/2+ x_offset;
        text_marker.pose.position.z = (node.segment.start.z + node.segment.end.z)/2 ;
        marker_array.markers.push_back(text_marker);
    }

    // 可视化边
    visualization_msgs::Marker edge_marker;
    edge_marker.header.frame_id = "camera_init";
    edge_marker.header.stamp = ros::Time::now();
    edge_marker.ns = ns + "_edges";
    edge_marker.action = visualization_msgs::Marker::ADD;
    edge_marker.pose.orientation.w = 1.0;
    edge_marker.id = 1000;
    edge_marker.type = visualization_msgs::Marker::LINE_LIST;
    edge_marker.scale.x = 0.05; // 线宽
    edge_marker.color.r = 0.5;
    edge_marker.color.g = 0.5;
    edge_marker.color.b = 0.5;
    edge_marker.color.a = 1.0;

    for (const auto& edge : graph.edges) {
        const auto& node1 = graph.nodes[edge.from];
        const auto& node2 = graph.nodes[edge.to];
        
        geometry_msgs::Point p1, p2;
        p1.x = (node1.segment.start.x + node1.segment.end.x)/2 ;
        p1.y = (node1.segment.start.y + node1.segment.end.y)/2+x_offset;
        p1.z = (node1.segment.start.z + node1.segment.end.z)/2;
        p2.x = (node2.segment.start.x + node2.segment.end.x)/2 ;
        p2.y = (node2.segment.start.y + node2.segment.end.y)/2+x_offset;
        p2.z = (node2.segment.start.z + node2.segment.end.z)/2;
        
        edge_marker.points.push_back(p1);
        edge_marker.points.push_back(p2);
    }
    marker_array.markers.push_back(edge_marker);
}
int FP =0;
// 可视化匹配结果
void visualizeMatches(const std::unordered_map<int, int>& matches, 
                     const LineGraph& main_graph, const LineGraph& sub_graph,
                      double x_offset,
                     visualization_msgs::MarkerArray& marker_array) {
    visualization_msgs::Marker match_marker;
    match_marker.header.frame_id = "camera_init";
    match_marker.header.stamp = ros::Time::now();
    match_marker.ns = "matches";
    match_marker.action = visualization_msgs::Marker::ADD;
    match_marker.pose.orientation.w = 1.0;
    match_marker.id = 2000;
    match_marker.type = visualization_msgs::Marker::LINE_LIST;
    match_marker.scale.x = 0.1; // 线宽
    match_marker.color.r = 0.0;
    match_marker.color.g = 1.0;
    match_marker.color.b = 0.0;
    match_marker.color.a = 1.0;
    bool flag_suc = true;
    for (const auto& [sub_id, main_id] : matches) {
        const auto& sub_node = sub_graph.nodes[sub_id];
        const auto& main_node = main_graph.nodes[main_id];
        
        geometry_msgs::Point p1, p2;
        // 子图中点
        p1.x = (sub_node.segment.start.x + sub_node.segment.end.x)/2;
        p1.y = (sub_node.segment.start.y + sub_node.segment.end.y)/2+ x_offset;
        p1.z = (sub_node.segment.start.z + sub_node.segment.end.z)/2;
        // 大图中点 (加上偏移量)
        p2.x = (main_node.segment.start.x + main_node.segment.end.x)/2;
        p2.y = (main_node.segment.start.y + main_node.segment.end.y)/2 ;
        p2.z = (main_node.segment.start.z + main_node.segment.end.z)/2;

        Point3D p3,p4;
        p3.x = (sub_node.segment.start.x + sub_node.segment.end.x)/2;
        p3.y = (sub_node.segment.start.y + sub_node.segment.end.y)/2;
        p3.z = (sub_node.segment.start.z + sub_node.segment.end.z)/2;
        // 大图中点 (加上偏移量)
        p4.x = (main_node.segment.start.x + main_node.segment.end.x)/2;
        p4.y = (main_node.segment.start.y + main_node.segment.end.y)/2 ;
        p4.z = (main_node.segment.start.z + main_node.segment.end.z)/2;
       

        double dis = (p3-p4).norm();
        if (dis>4)
        {
            std::cout<<"dis: "<<dis<<std::endl;
            flag_suc = false;
        }
        
        
        match_marker.points.push_back(p1);
        match_marker.points.push_back(p2);
    }
    if (!flag_suc)
    {
        FP++;
    }
    
    marker_array.markers.push_back(match_marker);
}


/////////////////////////////////////////   VF2匹配函数    ///////////////////////////////////////////
// VF2匹配函数
void performVF2Matching(LineGraph& main_graph, LineGraph& sub_graph,ros::Publisher& marker_pub,int& match_size) {
    // 执行匹配
    VF2LineMatcher matcher(sub_graph, main_graph);
    matcher.findBestMatch();

    // 匹配成功，可以在这里处理匹配结果
    // 可视化大图和子图
    visualization_msgs::MarkerArray marker_array;
    
    // 大图 (右侧，添加偏移量)
    std_msgs::ColorRGBA main_color;
    main_color.r = 1.0; main_color.g = 0.0; main_color.b = 0.0; main_color.a = 1.0;
    visualizeGraph(main_graph, marker_array, 0.0, "main", main_color);
    
    // 子图 (左侧)
    std_msgs::ColorRGBA sub_color;
    sub_color.r = 0.0; sub_color.g = 0.0; sub_color.b = 1.0; sub_color.a = 1.0;
    visualizeGraph(sub_graph, marker_array, -0.5, "sub", sub_color);
    
    match_size = matcher.all_matches.size();
    if(matcher.all_matches.size()>=1) {
        // 可视化匹配结果

        std::unordered_map<int, int> match_cur = matcher.getBestMatch();
        
        if (match_cur.size()>0)
        {
            matcher.printbestMatch();
            visualizeMatches(match_cur, main_graph, sub_graph,-0.5, marker_array);
           // Eigen::Matrix4d transform = matcher.getBestMatchTransform();
        }else{
            match_size = -1;
        }
    } 
    ros::Rate ratepub(10); // 10Hz 发布频率
    ros::Time start_time = ros::Time::now();
    ros::Duration display_duration(2.0); // 显示5秒

    while (ros::ok() && (ros::Time::now() - start_time) < display_duration)
    {
        // 发布可视化消息
        marker_pub.publish(marker_array);
        ratepub.sleep();
    }
    return;

}

/////////////////////////////////////////   其余    ///////////////////////////////////////////


void cleargraph()
{
    ikdtree_cur.Clear();
    result.clear();
    cur_segments.clear();
}

int main(int argc, char** argv) {
    ros::init(argc, argv, "load_and_match");
    ros::NodeHandle nh;
    //读取参数
    nh.param<int>("line_num",line_num, 0);

    // 1. 加载离线大图
    LineGraph main_graph;
    static LineGraph sub_graph;
    if (!loadGraphFromFile(main_graph, "/home/gk/线段vf2/line_small_ws/src/vf2/gragh.bin")) {
        return 1;
    }

    ros::Publisher marker_pub = nh.advertise<visualization_msgs::MarkerArray>("/vf2_visualization", 10);
    // 订阅线段数据
    ros::Subscriber sub = nh.subscribe("/Lines_registered", 100, segmentCallback);
    ros::Subscriber sub_imu = nh.subscribe("/livox/imu", 100, imu_segmentCallback);
 

    ros::Rate rate(10);
    bool first_flag = true;

    double sum_num =0;
    double success_num = 0;
    while (ros::ok())
    {
        /// 1.处理线段
        ros::spinOnce();
        if(first_flag)
        {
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
                
                first_flag = false;
            }
        }
 
        if (!processPendingSegments() ) 
        {
            rate.sleep();
            continue;
        }
        sum_num++; 

        sub_graph.nodes.clear();
        sub_graph.edges.clear();
        sub_graph.adjacency.clear();
        /// 2.小图加入节点 
        for(int i=0;i<cur_segments.size();i++)
        {
            auto seg = cur_segments[i];
            sub_graph.addNode(i, seg);
        }
        /// 3.小图节点连接
        for(int i=0;i<result.size();i++)
        {
            vector<int> r =  result[i];
            sub_graph.addEdge(r[0], r[1]);
        }

        /////////////////////////////////  判断是否进行匹配  ///////////////////////////////

        // 执行VF2匹配
        int match_size = 0;
        ROS_WARN("START MATCHING");
        performVF2Matching(main_graph, sub_graph, marker_pub, match_size);
        
        if (match_size==0) {
            // 匹配失败，清理小图
            ROS_WARN("VF2 matching failed, resetting sub-graph");
        } else if(match_size==1){
            ROS_INFO("VF2 matching succeeded");
            success_num++;
        } else if(match_size>1){
            ROS_WARN("VF2 matching have more than one result!!");
            success_num++;
        }else{
            ROS_WARN("VF2 matching error is too big");
        }


        for(auto& seg:cur_segments)
        {
            segment_queue.push_front(seg);
        }
        success_flag = true;
        front_segsize = segment_queue.size();

        
        cleargraph();
        std::cout<<" 精确率："<<success_num/sum_num<<std::endl;
        std::cout<<" 总数"<<sum_num<<std::endl;
        std::cout<<" 成功数："<<success_num<<std::endl;
        std::cout<<" FP数: "<<FP<<std::endl;
        rate.sleep();
    }
    // std::cout<<" 精确率："<<success_num/sum_num<<std::endl;
    return 0;
}