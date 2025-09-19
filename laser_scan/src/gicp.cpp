#include <iostream>
#include <pcl/io/pcd_io.h>
#include <pcl/point_types.h>
#include <pcl/registration/gicp.h>
#include <pcl/visualization/pcl_visualizer.h>
#include <boost/thread/thread.hpp>
#include <pcl/console/time.h>
 
using namespace std;
 
// 执行GICP配准，并返回最终的配准结果和变换矩阵
void perform_gicp(pcl::PointCloud<pcl::PointXYZ>::Ptr& source_cloud,
    pcl::PointCloud<pcl::PointXYZ>::Ptr& target_cloud,
    pcl::PointCloud<pcl::PointXYZ>::Ptr& icp_cloud,
    Eigen::Matrix4f& transformation_matrix, int iterations)
{
    // 创建GICP对象
    pcl::GeneralizedIterativeClosestPoint<pcl::PointXYZ, pcl::PointXYZ> gicp;
 
    // 设置KD树加速源点云与目标点云的匹配搜索
    pcl::search::KdTree<pcl::PointXYZ>::Ptr tree1(new pcl::search::KdTree<pcl::PointXYZ>);
    tree1->setInputCloud(source_cloud);
    pcl::search::KdTree<pcl::PointXYZ>::Ptr tree2(new pcl::search::KdTree<pcl::PointXYZ>);
    tree2->setInputCloud(target_cloud);
    gicp.setSearchMethodSource(tree1);
    gicp.setSearchMethodTarget(tree2);
 
    // 设置GICP的输入源和目标点云
    gicp.setInputSource(source_cloud);
    gicp.setInputTarget(target_cloud);
 
    // 设置GICP的配准参数
    gicp.setMaxCorrespondenceDistance(100);      // 设置最大匹配距离
    gicp.setTransformationEpsilon(1e-10);        // 设置最小变换差异作为终止条件
    gicp.setEuclideanFitnessEpsilon(0.001);      // 设置收敛条件：均方误差和
    gicp.setMaximumIterations(iterations);       // 设置最大迭代次数
 
    // 执行GICP配准
    gicp.align(*icp_cloud);
 
    // 判断配准是否收敛并输出相关信息
    if (gicp.hasConverged()) {
        std::cout << "\nGICP has converged, score is " << gicp.getFitnessScore() << std::endl;
        transformation_matrix = gicp.getFinalTransformation();
        std::cout << "变换矩阵：\n" << transformation_matrix << std::endl;
    }
    else {
        PCL_ERROR("GICP配准未能收敛。\n");
        exit(-1); // 如果未收敛，退出程序
    }
}
 
// 可视化配准前后的点云结果
void visualize_registration(pcl::PointCloud<pcl::PointXYZ>::Ptr& source,
    pcl::PointCloud<pcl::PointXYZ>::Ptr& target,
    pcl::PointCloud<pcl::PointXYZ>::Ptr& result)
{
    // 创建可视化窗口
    boost::shared_ptr<pcl::visualization::PCLVisualizer> viewer(new pcl::visualization::PCLVisualizer("配准结果"));
 
    // 设置背景颜色为黑色
    viewer->setBackgroundColor(0, 0, 0);
 
    // 使用红色显示目标点云
    pcl::visualization::PointCloudColorHandlerCustom<pcl::PointXYZ> target_color(target, 255, 0, 0);
    viewer->addPointCloud(target, target_color, "target cloud");
 
    // 使用绿色显示源点云
    pcl::visualization::PointCloudColorHandlerCustom<pcl::PointXYZ> source_color(source, 0, 255, 0);
    viewer->addPointCloud(source, source_color, "source cloud");
 
    // 使用蓝色显示配准后的点云
    pcl::visualization::PointCloudColorHandlerCustom<pcl::PointXYZ> result_color(result, 0, 0, 255);
    viewer->addPointCloud(result, result_color, "result cloud");
 
    // 启动可视化
    viewer->spin();
}
 
int main()
{
    pcl::console::TicToc time;
 
    // 加载源点云和目标点云
    pcl::PointCloud<pcl::PointXYZ>::Ptr target_cloud(new pcl::PointCloud<pcl::PointXYZ>);
    pcl::io::loadPCDFile<pcl::PointXYZ>("/home/gk/Downloads/pcd_time/j2.pcd", *target_cloud);
 
    pcl::PointCloud<pcl::PointXYZ>::Ptr source_cloud(new pcl::PointCloud<pcl::PointXYZ>);
    pcl::io::loadPCDFile<pcl::PointXYZ>("/home/gk/Downloads/pcd_time/j2_init.pcd", *source_cloud);
 
    // 打印读取的点云个数
    std::cout << "读取源点云个数：" << source_cloud->points.size() << std::endl;
    std::cout << "读取目标点云个数：" << target_cloud->points.size() << std::endl;
 
    // 初始化GICP参数和结果变量
    pcl::PointCloud<pcl::PointXYZ>::Ptr icp_cloud(new pcl::PointCloud<pcl::PointXYZ>);
    Eigen::Matrix4f transformation_matrix = Eigen::Matrix4f::Identity();
 
    // 执行GICP配准
    perform_gicp(source_cloud, target_cloud, icp_cloud, transformation_matrix, 35);
 
    // 可视化配准结果
    visualize_registration(source_cloud, target_cloud, icp_cloud);
 
    return 0;
}