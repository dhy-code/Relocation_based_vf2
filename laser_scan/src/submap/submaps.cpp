#include <ros/ros.h>
#include <sensor_msgs/PointCloud2.h>
#include <nav_msgs/Odometry.h>
#include <geometry_msgs/Transform.h>

#include <vector>
#include <chrono>
#include <math.h>

#include <pcl_conversions/pcl_conversions.h>
#include <pcl/point_cloud.h>
#include <pcl/point_types.h>
#include <pcl/registration/icp.h>
#include <pcl/io/pcd_io.h>
#include <pcl/filters/voxel_grid.h>
#include <pcl/filters/statistical_outlier_removal.h>
#include <pcl/filters/passthrough.h>

#include <Eigen/Core>

#include "../getLine.cpp"
#include "laser_scan/LineShow.h"
#include "laser_scan/LineShowArray.h"

#include <tf/LinearMath/Quaternion.h>
#include <tf/transform_listener.h>
#include <tf/transform_datatypes.h>
#include <tf/transform_broadcaster.h>
#include <tf_conversions/tf_eigen.h>
#include <tf2/LinearMath/Matrix3x3.h>
#include <tf2_geometry_msgs/tf2_geometry_msgs.h> 

#include <pcl/features/normal_3d.h>
#include <pcl/filters/extract_indices.h>
#include <pcl/segmentation/region_growing.h>
#include <pcl/search/kdtree.h>
#include <pcl/common/centroid.h>
#include <Eigen/Dense>
#include <sensor_msgs/Imu.h>

#ifndef SUBMAP_H
#define SUBMAP_H

namespace My_map{
    class LaserScanObj{
    public:
        int id_ = 0;
        sensor_msgs::PointCloud2 scan_;
        nav_msgs::Odometry pose_;
        sensor_msgs::Imu imu_;  // 添加IMU数据成员

        LaserScanObj(){};
        LaserScanObj(sensor_msgs::PointCloud2 pointcloud, nav_msgs::Odometry odom , sensor_msgs::Imu imu): scan_(pointcloud), pose_(odom),imu_(imu){

        }
        LaserScanObj(int id, sensor_msgs::PointCloud2 pointcloud, nav_msgs::Odometry odom, sensor_msgs::Imu imu): 
            id_(id), scan_(pointcloud), pose_(odom), imu_(imu) {}
    };



// 可以每多少帧组成一个submap
    class submap{
    public:
        int id_;
        /// 计数器变量，用于记录数量
        int counter_ = 0 ;
        int cap_;
        std::vector<LaserScanObj> Lasers_;

        pcl::PointCloud<pcl::PointXYZ> gather_pointcloud;
        Eigen::Matrix4f first_transform;
        nav_msgs::Odometry first_Odom;
        double last_odompoint;

        sensor_msgs::Imu average_imu_;  // 存储平均IMU数据
        std::vector<sensor_msgs::Imu> imu_data_;  // 存储所有IMU数据

        bool first_frame = true;

        submap(){};
        submap(int id, int cap) :id_(id), cap_(cap){
            Lasers_.reserve(cap);
        }
        int update(const sensor_msgs::PointCloud2::Ptr &scan_msgs, const nav_msgs::Odometry::Ptr &odom_msgs, const sensor_msgs::Imu::Ptr &imu_msgs = nullptr){

            sensor_msgs::PointCloud2 pointcloud = *scan_msgs.get();
            nav_msgs::Odometry odom = *odom_msgs.get();

            sensor_msgs::Imu imu;
            if (imu_msgs) {
                imu = *imu_msgs.get();
                imu_data_.push_back(imu);
            }

            Lasers_.push_back(LaserScanObj(id_,pointcloud, odom, imu));
            /* -------------------开始处理叠加等问题---------------------*/
            geometry_msgs::Pose pose_ = odom_msgs->pose.pose;
            tf::Pose tf_pose_;
            tf::poseMsgToTF(pose_, tf_pose_);

            tf::Transform tf_transform_;
            tf_transform_.setBasis(tf_pose_.getBasis());
            tf_transform_.setOrigin(tf_pose_.getOrigin());

            Eigen::Affine3d transform;
            tf::transformTFToEigen(tf_transform_, transform); // Convert tf_transform_ to Eigen::Affine3d

            Eigen::Matrix4f transform_matrix = transform.matrix().cast<float>();         
            if (first_frame)
            {
                first_Odom = *odom_msgs.get();
                first_transform = transform_matrix;
                first_frame = false;

            }

            // Compute relative transform
            Eigen::Matrix4f relative_transform = first_transform.inverse() * transform_matrix;

            pcl::PointCloud<pcl::PointXYZ>::Ptr cloud(new pcl::PointCloud<pcl::PointXYZ>);
            pcl::PointCloud<pcl::PointXYZ>::Ptr transformed_cloud(new pcl::PointCloud<pcl::PointXYZ>);
            pcl::fromROSMsg(*scan_msgs, *cloud);
            pcl::transformPointCloud(*cloud, *transformed_cloud, relative_transform);

            gather_pointcloud += *transformed_cloud;


            cloud.reset();
            transformed_cloud.reset();

            id_ += 1;
            double distance = sqrt(pow(odom_msgs->pose.pose.position.x - first_Odom.pose.pose.position.x, 2) + pow(odom_msgs->pose.pose.position.y - first_Odom.pose.pose.position.y, 2) + pow(odom_msgs->pose.pose.position.z - first_Odom.pose.pose.position.z, 2));
            if (distance > 6){
                last_odompoint = distance;
                return -1;
            }
            return 0;
        }

        void calculateAverageImu() 
        {
            if (imu_data_.empty()) return;
                    
            // 初始化累加器
            geometry_msgs::Vector3 linear_acc_sum;
            geometry_msgs::Vector3 angular_vel_sum;
            geometry_msgs::Quaternion orientation_sum;
            double orientation_count = 0;  
            // 累加所有IMU数据
            for ( auto& imu : imu_data_) {

                linear_acc_sum.x += imu.linear_acceleration.x;
                linear_acc_sum.y += imu.linear_acceleration.y;
                linear_acc_sum.z += imu.linear_acceleration.z;
                
                angular_vel_sum.x += imu.angular_velocity.x;
                angular_vel_sum.y += imu.angular_velocity.y;
                angular_vel_sum.z += imu.angular_velocity.z;
                
            }
            // 计算平均值
            size_t count = imu_data_.size();
            average_imu_.linear_acceleration.x = linear_acc_sum.x / count;
            average_imu_.linear_acceleration.y = linear_acc_sum.y / count;
            average_imu_.linear_acceleration.z = linear_acc_sum.z / count;
            
            average_imu_.angular_velocity.x = angular_vel_sum.x / count;
            average_imu_.angular_velocity.y = angular_vel_sum.y / count;
            average_imu_.angular_velocity.z = angular_vel_sum.z / count;
            // 设置时间戳为最后一个IMU数据的时间
            average_imu_.header = imu_data_.back().header;
        }

    };

    struct Point3D { float x, y, z; };

    /// / ////////////////////////////////////////////////////////MAP////////////
    class Map{
    public:
        bool save_pcd_enable_ = true;

        std::vector<submap> map_;
        int index = -1;
        int submap_cap;
        
        // 存储上一个子地图的点云
        pcl::PointCloud<pcl::PointXYZ>::Ptr previous_submap_cloud;
        // 存储上一个子地图的变换矩阵
        Eigen::Matrix4f previous_submap_transform;
        bool has_previous_submap = false;

        ros::Publisher merged_submap_node_;
        ros::Publisher icp_submap_node_;
        ros::Publisher init_odom_msg;

        ros::Publisher lines_msg;
        ros::Publisher average_imu_pub_;  // 添加IMU发布器

        Map(){
            submap_cap = 50;
            previous_submap_cloud.reset(new pcl::PointCloud<pcl::PointXYZ>);
        }
        Map(int cap, bool enable) : submap_cap(cap), index(-1), save_pcd_enable_(enable){
            previous_submap_cloud.reset(new pcl::PointCloud<pcl::PointXYZ>);
        }
        
        
        // 坐标变换函数
        Point3D restoreToWorldCoordinates(
            const Point3D& local_point,
            const Eigen::Matrix4f& first_transform
        ) {
            // 将Point3D转换为齐次坐标（Eigen::Vector4f）
            Eigen::Vector4f p_local(local_point.x, local_point.y, local_point.z, 1.0f);
            
            // 应用变换矩阵（世界坐标系 = first_transform * 局部坐标系）
            Eigen::Vector4f p_global = first_transform * p_local;
            Point3D pout;
            pout.x = p_global[0];
            pout.y = p_global[1];
            pout.z = p_global[2];

            // 返回结果（非齐次坐标）
            return pout;
        }



        Eigen::Quaternionf rotation_quaternion_grav;
        float rotation_angle_x;
        float rotation_angle_y;
        Eigen::Quaternionf get_gravity_align_rotation(const sensor_msgs::Imu &msg_in) 
        {
            Eigen::Vector3f grav_world;
            grav_world.x() = msg_in.linear_acceleration.x;
            grav_world.y() = msg_in.linear_acceleration.y;
            grav_world.z() = msg_in.linear_acceleration.z;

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
       
        int pcd_num =0;
        void update(const sensor_msgs::PointCloud2::Ptr &scan_msgs, const nav_msgs::Odometry::Ptr &odom_msgs, const sensor_msgs::Imu::Ptr &imu_msgs = nullptr){
            if (index == -1){
                map_.push_back(submap(0, submap_cap));
                index += 1;
            }
            int valid = map_[index].update(scan_msgs, odom_msgs,imu_msgs);
            if (valid == -1){
                /*------------------------Merge Submap------------------------*/
                nav_msgs::Odometry::Ptr publish_odom(new nav_msgs::Odometry);
                *publish_odom = map_[index].first_Odom;
                publish_odom->header.frame_id = "odom";
                publish_odom->child_frame_id = "base_link";
                //publish_odom->transform
                publish_odom->header.stamp = map_[index].Lasers_[0].scan_.header.stamp;
                init_odom_msg.publish(*publish_odom);

                sensor_msgs::PointCloud2::Ptr merged_pointcloud_(new sensor_msgs::PointCloud2);
                sensor_msgs::PointCloud2::Ptr combined_pointcloud_(new sensor_msgs::PointCloud2);

                map_[index].calculateAverageImu();
                Eigen::Quaternionf rotation_quaternion_grav;
                // 发布平均IMU数据
                if (!map_[index].imu_data_.empty()) {
                    rotation_quaternion_grav= get_gravity_align_rotation(map_[index].average_imu_);
                    //ROS_INFO("Published average IMU data for submap %d", index);
                }
            
                // 当前子地图的点云
                pcl::PointCloud<pcl::PointXYZ>::Ptr current_submap_cloud(new pcl::PointCloud<pcl::PointXYZ>);
                *current_submap_cloud = map_[index].gather_pointcloud;
                
                // 合并当前子地图和上一个子地图的点云
                pcl::PointCloud<pcl::PointXYZ>::Ptr combined_cloud(new pcl::PointCloud<pcl::PointXYZ>);
                *combined_cloud = *current_submap_cloud;
                
                if (has_previous_submap) {
                    // 如果有上一个子地图，需要将其点云转换到当前子地图的坐标系下
                    pcl::PointCloud<pcl::PointXYZ>::Ptr transformed_previous_cloud(new pcl::PointCloud<pcl::PointXYZ>);
                    Eigen::Matrix4f transform_between_submaps = map_[index].first_transform.inverse() * previous_submap_transform;
                    
                    // 应用变换
                    pcl::transformPointCloud(*previous_submap_cloud, *transformed_previous_cloud, transform_between_submaps);
                    
                    // 合并转换后的点云
                    *combined_cloud += *transformed_previous_cloud;
                    //pcl::io::savePCDFile("/home/gk/线段vf2/line_small_ws/src/laser_scan/pcd/4.pcd", *current_submap_cloud);
                    //pcl::io::savePCDFile("/home/gk/线段vf2/line_small_ws/src/laser_scan/pcd/5.pcd", *combined_cloud);
                   
                    pcl::VoxelGrid<pcl::PointXYZ> voxel_grid_filter;
                    voxel_grid_filter.setInputCloud(combined_cloud);
                    voxel_grid_filter.setLeafSize(0.05,0.05,0.05); // 设置体素大小,即voxel_size
                    voxel_grid_filter.filter(*combined_cloud);
                    ROS_INFO("Combined current submap with transformed previous submap, total points: %lu", transformed_previous_cloud->size());
                    transformed_previous_cloud.reset();
                }
                
                // 将当前子地图的点云转换为ROS消息用于发布
                pcl::toROSMsg(*current_submap_cloud, *merged_pointcloud_);
                // 将合并后的点云转换为ROS消息用于线段检测
                pcl::toROSMsg(*combined_cloud, *combined_pointcloud_);
                
                std::vector<pcl::PointIndices> clusters;

                My_line:: my_lines line;
                // 使用合并后的点云进行线段检测
                double last_point = map_[index].last_odompoint;
                std::vector<My_line::LineShow> Lines=line.getPlaneLineCorner(pcd_num,last_point,*combined_pointcloud_, rotation_quaternion_grav, publish_odom->pose.pose.position.z);
                pcd_num++;
                // 保存当前子地图的点云作为下一次的上一个子地图
                previous_submap_cloud->clear();
                *previous_submap_cloud = *current_submap_cloud;
                previous_submap_transform = map_[index].first_transform;
                has_previous_submap = true;
                
                publish_odom.reset();
                //ROS_INFO("Published %lu corners", Corners.size());
                //std::cout<<"point "<<Corners.size()<<std::endl;
                ros::NodeHandle nh;  // 创建节点句柄
                //ros::Publisher pubCorners = nh.advertise<laser_scan::CornerShowArray>("/corners_registered", 100000);
    Eigen::Matrix4f first_transform_cur =  map_[index].first_transform;
    laser_scan::LineShowArray msg;
    //msg.odom = *publish_odom;
    for (const auto& line : Lines)
    {
        // Create a ROS message for each lineShow
        Point3D p1,p2,p1_global,p2_global;
        p1.x = line.corners[0][0];
        p1.y = line.corners[0][1];
        p1.z = line.corners[0][2];
        p2.x = line.corners[1][0];
        p2.y = line.corners[1][1]; 
        p2.z = line.corners[1][2];
        p1_global = restoreToWorldCoordinates(p1,first_transform_cur);
        p2_global = restoreToWorldCoordinates(p2,first_transform_cur);

        laser_scan::LineShow line_msg;
        line_msg.flag = line.flag;  
        line_msg.corner1 = {p1_global.x, p1_global.y, p1_global.z};
        line_msg.corner2 = {p2_global.x, p2_global.y, p2_global.z};
        // Push the converted corner message into the vector in the main message
        msg.Lines.push_back(line_msg);
    }
    lines_msg.publish(msg);

    
                ROS_INFO("Published %lu lines from combined cloud with %lu points", 
                         msg.Lines.size(), 
                         combined_cloud->size());
                
                // 发布当前子地图的点云（不是合并的点云）
                merged_pointcloud_->header.frame_id = "camera_init";
                merged_pointcloud_->header.stamp = map_[index].Lasers_[0].scan_.header.stamp;
                merged_submap_node_.publish(*merged_pointcloud_);
                
                // 清理指针
                merged_pointcloud_.reset();
                combined_pointcloud_.reset();
                current_submap_cloud.reset();
                combined_cloud.reset();

                /*------------------------Merge Submap------------------------*/

                ROS_INFO("\033[34m submap %d is created, previous submap saved with %lu points \033[0m", 
                         index, previous_submap_cloud->size());

                map_.push_back(submap(0, submap_cap));
                index += 1;
                map_[index].update(scan_msgs, odom_msgs, imu_msgs);
                //return;
                // ICP
                /*------------------------ICP------------------------*/

            }
        }

    };
}



#endif