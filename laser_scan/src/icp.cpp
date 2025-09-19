#include <iostream>
#include <pcl/io/pcd_io.h>
#include <pcl/point_types.h>
#include <pcl/registration/icp.h>
#include <pcl/filters/voxel_grid.h>  // 体素滤波头文件
#include <pcl/console/time.h>

int main(int argc, char** argv)
{
    // ==================== 1. 加载原始点云 ====================
    pcl::PointCloud<pcl::PointXYZ>::Ptr cloud_in_raw(new pcl::PointCloud<pcl::PointXYZ>);
    pcl::PointCloud<pcl::PointXYZ>::Ptr cloud_out_raw(new pcl::PointCloud<pcl::PointXYZ>);

    if (pcl::io::loadPCDFile<pcl::PointXYZ>("/home/gk/Downloads/pcd_time/j1.pcd", *cloud_in_raw) == -1 ||
        pcl::io::loadPCDFile<pcl::PointXYZ>("/home/gk/Downloads/pcd_time/j1_init.pcd", *cloud_out_raw) == -1)
    {
        std::cerr << "Error loading PCD files!" << std::endl;
        return -1;
    }

    std::cout << "原始点云数量 (source/target): " 
              << cloud_in_raw->size() << " / " << cloud_out_raw->size() << std::endl;

    // ==================== 2. 点云降采样处理 ====================
    pcl::PointCloud<pcl::PointXYZ>::Ptr cloud_in(new pcl::PointCloud<pcl::PointXYZ>);
    pcl::PointCloud<pcl::PointXYZ>::Ptr cloud_out(new pcl::PointCloud<pcl::PointXYZ>);

    // 创建体素滤波对象
    pcl::VoxelGrid<pcl::PointXYZ> voxel_filter;
    voxel_filter.setLeafSize(0.9f, 0.9f, 0.9f);  // 设置5cm的体素尺寸

    // 对输入点云进行滤波
    voxel_filter.setInputCloud(cloud_in_raw);
    voxel_filter.filter(*cloud_in);

    // 对目标点云进行滤波
    voxel_filter.setInputCloud(cloud_out_raw);
    voxel_filter.filter(*cloud_out);

    std::cout << "降采样后点云数量 (source/target): " 
              << cloud_in->size() << " / " << cloud_out->size() << std::endl;

    // ==================== 3. ICP配准 ====================
    pcl::console::TicToc timer;
    timer.tic();

    pcl::IterativeClosestPoint<pcl::PointXYZ, pcl::PointXYZ> icp;
    icp.setInputCloud(cloud_in);
    icp.setInputTarget(cloud_out);
    
    // 设置ICP参数
    icp.setMaximumIterations(50);
    icp.setTransformationEpsilon(1e-8);
    icp.setEuclideanFitnessEpsilon(1);
    icp.setMaxCorrespondenceDistance(0.5);  // 设置更小的对应点距离阈值

    pcl::PointCloud<pcl::PointXYZ> Final;
    icp.align(Final);

    // ==================== 4. 输出结果 ====================
    std::cout << "ICP配准耗时: " << timer.toc() << " ms" << std::endl;
    std::cout << "是否收敛: " << icp.hasConverged() << std::endl;
    std::cout << "匹配误差: " << icp.getFitnessScore() << std::endl;
    std::cout << "变换矩阵:\n" << icp.getFinalTransformation() << std::endl;

    return 0;
}