// 这个函数就是现在的简单的情况


#include <ros/ros.h>
#include <string>
#include "submap/submaps.cpp"
#include <vector>
#include <deque>
#include <mutex>
#include <thread>
#include <csignal>
#include <message_filters/subscriber.h>
#include <message_filters/time_synchronizer.h>
#include <message_filters/sync_policies/approximate_time.h>
#include <sensor_msgs/PointCloud2.h>
#include <pcl_conversions/pcl_conversions.h>
#include <pcl/filters/passthrough.h>

#include <Eigen/Dense>
#include <pcl/point_cloud.h>
#include <pcl/point_types.h>
#include <nav_msgs/Odometry.h>

#include "./getLine_small.cpp"
#include "laser_scan/LineShow.h"
#include "laser_scan/LineShowArray.h"
#include <sensor_msgs/Imu.h>

int submap_cap = 0;
double distance_thre = 10.0;
std::string laser_node_name = "";
std::string odom_node_name = "";
std::string laser_name_d = "";
std::string odom_name_d = "";
std::string laser_name_c = "";
std::string odom_name_c = "";
ros::Subscriber subOdom, subPointCloud;
ros::Publisher cloud_pub;
My_map::Map* map_c;



bool exit_flag = false;

/*----------------------初始化变量配置-------------------------*/

bool enable_pcd_save = false;
/*------------------------------------------------------------*/


pcl::PointCloud<pcl::PointXYZ>::Ptr merged_cloud_1(new pcl::PointCloud<pcl::PointXYZ>);


std::deque<nav_msgs::Odometry::Ptr> Odom;
std::deque<sensor_msgs::PointCloud2::Ptr> PC2;
std::mutex lc_Odom, lc_PC2;

nav_msgs::Odometry::Ptr my_odom_msgs;
bool my_first_frame = true;
Eigen::Matrix4f my_first_transform;
nav_msgs::Odometry my_first_Odom;


std::string imu_node_name = "";
ros::Subscriber subImu;
std::deque<sensor_msgs::Imu::Ptr> IMU;
std::mutex lc_IMU;

// IMU回调函数
void ImuCallBack(const sensor_msgs::Imu::Ptr &imu_msgs) {
    IMU.push_back(imu_msgs);
}

void LaserscanCallback(const sensor_msgs::PointCloud2::Ptr &scan_msgs){
    ROS_INFO_STREAM(
            "PointCloudCallBack:" <<
            "Sequence : " << scan_msgs->header.seq <<
            ", time stamp : " << scan_msgs->header.stamp <<
            ", frame id : " << scan_msgs->header.frame_id
            );
    PC2.push_back(scan_msgs);
}  

void OdomCallBack(const nav_msgs::Odometry::Ptr &odom_msgs){
    my_odom_msgs=odom_msgs;
    Odom.push_back(odom_msgs);
}

void LaserscanCallback1(const sensor_msgs::PointCloud2::Ptr &scan_msgs){
        auto x = my_odom_msgs->pose.pose.position.x;
        auto y = my_odom_msgs->pose.pose.position.y;
        auto z = my_odom_msgs->pose.pose.position.z;
        double current_odom_xyz = x * x + y * y + z * z;
        //ROS_INFO("odom num : %f x : %f, y : %f, z : %f", current_odom_xyz, x, y, z);
        
        pcl::PointCloud<pcl::PointXYZ>::Ptr cloud(new pcl::PointCloud<pcl::PointXYZ>);
        pcl::PointCloud<pcl::PointXYZ>::Ptr transformed_cloud(new pcl::PointCloud<pcl::PointXYZ>);
        pcl::fromROSMsg(*scan_msgs, *cloud);
        geometry_msgs::Pose pose_ = my_odom_msgs->pose.pose;
        tf::Pose tf_pose_;
        tf::poseMsgToTF(pose_, tf_pose_);
        tf::Transform tf_transform_;
        tf_transform_.setBasis(tf_pose_.getBasis());
        tf_transform_.setOrigin(tf_pose_.getOrigin());
        Eigen::Affine3d transform;
        tf::transformTFToEigen(tf_transform_, transform); // Convert tf_transform_ to Eigen::Affine3d
        Eigen::Matrix4f transform_matrix = transform.matrix().cast<float>(); 
        //transformPointCloud1(cloud,my_odom_msgs);
        if (my_first_frame)
        {
            my_first_Odom = *my_odom_msgs.get();
            my_first_transform = transform_matrix; 
            my_first_frame = false;
        }
        Eigen::Matrix4f relative_transform =my_first_transform.inverse() * transform_matrix;
        pcl::transformPointCloud(*cloud, *transformed_cloud, relative_transform);
        *merged_cloud_1+=*transformed_cloud;
        cloud.reset();
        transformed_cloud.reset();
}   

void sync_process(const sensor_msgs::PointCloud2ConstPtr &scan_msgs, const nav_msgs::OdometryConstPtr &odom_msgs){
    sensor_msgs::PointCloud2::Ptr pcurrentPointcloud(new sensor_msgs::PointCloud2());
    nav_msgs::Odometry::Ptr pcurrentOdom(new nav_msgs::Odometry());
    sensor_msgs::Imu::Ptr pcurrentImu;

    *pcurrentPointcloud = *scan_msgs;
    *pcurrentOdom = *odom_msgs;

    if (!IMU.empty()) {
        pcurrentImu = IMU.back();
        while (!IMU.empty())
        {
            IMU.pop_back();
        }
    }
    map_c->update(pcurrentPointcloud, pcurrentOdom, pcurrentImu);

}

void merge(){
    // 时间戳要不要同步
    // 对于里程计和scan应当是同步发送的
    // 更确切来说，里程计应当就是scan的时间戳
    //
    while(ros::ok()){
        if (exit_flag){
            return;
        }
        sensor_msgs::PointCloud2::Ptr pcurrentPointcloud(new sensor_msgs::PointCloud2());
        nav_msgs::Odometry::Ptr pcurrentOdom(new nav_msgs::Odometry());

        if(!Odom.empty() and !PC2.empty()){
            // 工作流程
            map_c->update(pcurrentPointcloud, pcurrentOdom);
        }
    }
    
    return;

}


void sig_int_handle(int sig){

    exit_flag = true;
    ROS_WARN("catched signal %d", sig);
    delete map_c;
    return;
}

int main(int argc, char ** argv){


    //auto start = std::chrono::seconds ;·
    
    ROS_INFO("start");
    ros::init(argc, argv, "camera_init");
    ros::NodeHandle nh;

    int node_id = 0;

    nh.param<std::string>("imu_name", imu_node_name, "/livox/imu");

    nh.param<int>("submap_capacity", submap_cap, 10);
    nh.param<std::string>("laser_name", laser_node_name, "/cloud_registered_body");
    nh.param<std::string>("Odometry", odom_node_name, "/Odometry");
    nh.param<bool>("save_pcd_enable", enable_pcd_save, false);
    nh.param<double>("distance_thre", distance_thre, 10.0);
    nh.param<int>("node_id", node_id, 0);

    nh.param<std::string>("laser_name_d", laser_name_d,"/distance_merged");
    nh.param<std::string>("odom_name_d", odom_name_d, "/distance_submap_odom");


    /*--------------------------publisher node name---------------------------*/
    std::string node_name_map_c_submap = "sub_submap_" + std::to_string(node_id);
    std::string node_name_map_c_odom = "sub_odom_" + std::to_string(node_id);
    nh.param<std::string>("laser_name_c", laser_name_c,node_name_map_c_submap);
    nh.param<std::string>("odom_name_c", odom_name_c, node_name_map_c_odom);
    /*--------------------------publisher node name---------------------------*/


    /*---------------------num threshold submap---------------------*/
    map_c = new My_map::Map(submap_cap, enable_pcd_save);
    map_c->merged_submap_node_ = nh.advertise<sensor_msgs::PointCloud2>(node_name_map_c_submap, 100);
    //map_c->icp_submap_node_ = nh.advertise<sensor_msgs::PointCloud2>("/icp_node", 100);
    map_c->init_odom_msg = nh.advertise<nav_msgs::Odometry>(node_name_map_c_odom, 100);
    map_c->lines_msg = nh.advertise<laser_scan::LineShowArray>("/Lines_registered", 100000);
    map_c->average_imu_pub_ = nh.advertise<sensor_msgs::Imu>("/average_imu", 100);
    

    message_filters::Subscriber<sensor_msgs::PointCloud2> cloud_sub(nh, laser_node_name, 100);
    message_filters::Subscriber<nav_msgs::Odometry> odom_sub(nh, odom_node_name, 100);
    //message_filters::Subscriber<sensor_msgs::PointCloud2> cloud_d(nh, laser_name_d, 1000000);
    //message_filters::Subscriber<nav_msgs::Odometry> odom_d(nh, odom_name_d, 100);
    // message_filters::Subscriber<sensor_msgs::PointCloud2> cloud_c(nh, laser_name_c, 1000000);
    // message_filters::Subscriber<nav_msgs::Odometry> odom_c(nh, odom_name_c, 100);

    typedef message_filters::sync_policies::ApproximateTime<sensor_msgs::PointCloud2, nav_msgs::Odometry> MyPolicy;
    message_filters::Synchronizer<MyPolicy> sync(MyPolicy(100), cloud_sub, odom_sub); ///调用库里的同步函数
    sync.registerCallback(boost::bind(&sync_process,_1, _2));
    //subOdom = nh.subscribe(odom_node_name, 10000, OdomCallBack);
    //subPointCloud = nh.subscribe(laser_node_name, 10000, LaserscanCallback);
    //subPointCloud = nh.subscribe(laser_name_d, 1000000, LaserscanCallback1);
    //subOdom = nh.subscribe(odom_name_d, 10000, OdomCallBack);
    subOdom = nh.subscribe(odom_name_c, 10000, OdomCallBack);
    subPointCloud = nh.subscribe(laser_name_c, 1000000, LaserscanCallback1);
    // 添加IMU订阅
    subImu = nh.subscribe(imu_node_name, 10000, ImuCallBack);

    signal(SIGINT, sig_int_handle);
    ros::spin();
    return 0;
}
