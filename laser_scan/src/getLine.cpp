#include <pcl/filters/voxel_grid.h>
#include <pcl/io/pcd_io.h>
#include <pcl/features/normal_3d.h>
#include <pcl/segmentation/region_growing.h>
#include <chrono>
#include <pcl/segmentation/extract_clusters.h>
#include <pcl/filters/statistical_outlier_removal.h>
#include <pcl/common/distances.h>  
#include <pcl/filters/passthrough.h>
#include <pcl/segmentation/sac_segmentation.h>
#include <pcl_conversions/pcl_conversions.h>

#ifndef GETLINE_H
#define GETLINE_H



namespace My_line{
struct my_point{
    pcl::PointXYZ point;
    float length;
    int index;
    int id;
};
struct LineShow {
    Eigen::Vector3f corners[2];  // 2个端点
    bool flag;
};
class my_lines{
    public:



// 计算两点之间的欧几里得距离
float computeDistance(const pcl::PointXYZ& p1, const pcl::PointXYZ& p2) {
    return std::sqrt(std::pow(p1.x - p2.x, 2) + std::pow(p1.y - p2.y, 2) + std::pow(p1.z - p2.z, 2));
}
// 计算两个点之间的欧几里得距离
float distance(const Eigen::Vector3f& p1, const Eigen::Vector3f& p2) {
    return (p1 - p2).norm();
}

// 修改Line_result中距离小于0.1的corners为它们的中点
void modifyLines(std::vector<LineShow>& Line_result) {
    for (size_t i = 0; i < Line_result.size(); ++i) {
        for (size_t j = i + 1; j < Line_result.size(); ++j) {
            // 计算两个corners端点的距离
            float dist1 = distance(Line_result[i].corners[0], Line_result[j].corners[0]);
            float dist2 = distance(Line_result[i].corners[1], Line_result[j].corners[1]);
            float dist3 = distance(Line_result[i].corners[0], Line_result[j].corners[1]);
            float dist4 = distance(Line_result[i].corners[1], Line_result[j].corners[0]);

            // 如果任意一对端点的距离小于0.1，则将其修改为中点
            if (dist1 < 0.2f) {
                Eigen::Vector3f mid = (Line_result[i].corners[0] + Line_result[j].corners[0]) / 2;
                Line_result[i].corners[0] = mid;
                Line_result[j].corners[0] = mid;
            }
            if (dist2 < 0.2f) {
                Eigen::Vector3f mid = (Line_result[i].corners[1] + Line_result[j].corners[1]) / 2;
                Line_result[i].corners[1] = mid;
                Line_result[j].corners[1] = mid;
            }
            if (dist3 < 0.2f) {
                Eigen::Vector3f mid = (Line_result[i].corners[0] + Line_result[j].corners[1]) / 2;
                Line_result[i].corners[0] = mid;
                Line_result[j].corners[1] = mid;
            }
            if (dist4 < 0.2f) {
                Eigen::Vector3f mid = (Line_result[i].corners[1] + Line_result[j].corners[0]) / 2;
                Line_result[i].corners[1] = mid;
                Line_result[j].corners[0] = mid;
            }
        }
    }
}

void make_Line(std::vector<my_point>& result, std::vector<LineShow>& Line_result, double x_limits) {
    while (!result.empty()) {
        my_point& current = result.back();
        result.pop_back();
        if (current.length == -1) continue;  // 跳过长度为-1的点
        LineShow my_Line;
        // 将 pcl::PointXYZ 转换为 Eigen::Vector3f 进行加法运算
        Eigen::Vector3f point_eigen(current.point.x, current.point.y, current.point.z);
        // 计算沿着plane向量延伸current.length的点
        Eigen::Vector3f direction = {0,0,1};  // 规范化plane向量
        Eigen::Vector3f new_point = point_eigen + direction * current.length;  // 计算终点
        // 将结果转换回 pcl::PointXYZ
        my_Line.corners[0] = point_eigen;
        my_Line.corners[1] = {new_point.x(), new_point.y(), new_point.z()}; // 转换回 pcl::PointXYZ
        // 根据条件设置flag
        if (((current.point.x)-x_limits) > (-0.5) || current.point.x+3<0.5 || (fabs(current.point.y)-15) > (-0.5)) {
            continue;
        } else {
            my_Line.flag = false;
        }
        //std::cout<<"corners[0]: "<< current.point.x<<" "<<current.point.y<<" "<<current.point.z<<std::endl;
        //std::cout<<"corners[1]: "<< new_point.x()<<" "<<new_point.y()<<" "<<new_point.z()<<std::endl;
        Line_result.push_back(my_Line);  // 将计算出的LineShow添加到结果中
    }
}

std::vector<my_point> mergePoints(std::vector<my_point>& result, float threshold = 0.2) {
    std::vector<my_point> mergedResult;
    
    while (!result.empty()) {
        my_point current = result.back();
        result.pop_back();
        
        bool merged = false;
        for (auto& mergedPoint : mergedResult) {
            // 如果两点之间的距离小于 threshold，则合并
            if (computeDistance(current.point, mergedPoint.point) < threshold) {
                // 计算新的中点
                //std::cout<<"count point 1"<<std::endl;
                pcl::PointXYZ newPoint(
                    (current.point.x + mergedPoint.point.x) / 2,
                    (current.point.y + mergedPoint.point.y) / 2,
                    (current.point.z + mergedPoint.point.z) / 2
                );
                // 选择较大的长度
                float newLength = std::max(current.length, mergedPoint.length);
                // 更新合并后的点
                mergedPoint.point = newPoint;
                mergedPoint.length = newLength;
                merged = true;
                break;
            }
        }
        if (!merged) {
            // 如果没有合并，将当前点添加到结果中
            mergedResult.push_back(current);
        }
    }
    
    return mergedResult;
}
// 计算每个端点的高度
float calculateHeight(const pcl::PointXYZ& input_point, pcl::PointCloud<pcl::PointXYZ>::Ptr cloud, float min_z,float z_max) {
    pcl::PointCloud<pcl::PointXYZ>::Ptr filtered_cloud(new pcl::PointCloud<pcl::PointXYZ>);
    
    // 按照x(-0.1, 0.1) 和 y(-0.1, 0.1)范围筛选点云
    for (const auto& point : cloud->points) {
        if (point.x >= input_point.x - 0.3 && point.x <= input_point.x + 0.3 &&
            point.y >= input_point.y - 0.3 && point.y <= input_point.y + 0.3) {
            filtered_cloud->points.push_back(point);
        }
    }

    // 按照z轴方向延伸点云并统计每隔0.05的点数量
    std::vector<int> count_array;
    // float z_max_filtered = 4.0f;            ////需要根据实际情况更改
    
    // 统计点的数量
    for (float z = min_z; z <= z_max; z += 0.05) {
        int count = 0;
        for (const auto& point : filtered_cloud->points) {
            if (std::fabs(point.z - z) < 0.025) { // 宽度为0.05的范围
                count++;
            }
        }
        count_array.push_back(count);
    }
    //std::cout<<"z_min: "<<min_z<<" z_max: " << z_max<<"count_array.size():"<< count_array.size()<<std::endl;

    // 查找合适的z高度
    int num_points = count_array.size();
    float sum=0.0;
    
    int cnt=0;
    for(int m=10;m<(num_points-20);m++)
    {
        sum+=count_array[m];
        cnt++;
    }
    float mean = sum/cnt;
    int num= mean /1.2;
    for (int i = 10; i < num_points - 3; ++i) {
        if (count_array[i + 1]<0.2*mean && count_array[i + 2]<0.2*mean && count_array[i + 3]<0.2*mean )
        {
            return -1.0;   ///对于斜切边不提取线段
        }
        
        if ((std::fabs(count_array[i + 1] - mean) > num) && (std::fabs(count_array[i + 2] - mean) > num) && (std::fabs(count_array[i + 3] - mean) > num)) {
            std::cout<<"height: "<<( i * 0.05)<<std::endl;
            return ( i * 0.05);
        } 
    }

    return z_max - min_z; // 
}


void findTwoFarthestPoints(
    const pcl::PointCloud<pcl::PointXYZ>::Ptr& projected_cloud, 
    const pcl::PointIndices& cluster_indices,
    pcl::PointXYZ& min_point, 
    pcl::PointXYZ& max_point) 
{
    float maxDistance = 0.0f;

    // Loop through the cluster indices to find the two farthest points
    for (size_t i = 0; i < cluster_indices.indices.size(); ++i) {
        for (size_t j = i + 1; j < cluster_indices.indices.size(); ++j) {
            pcl::PointXYZ point1 = projected_cloud->points[cluster_indices.indices[i]];
            pcl::PointXYZ point2 = projected_cloud->points[cluster_indices.indices[j]];

            // Calculate the Euclidean distance between point1 and point2
            float dist = pcl::euclideanDistance(point1, point2);

            // If this distance is larger than the current maxDistance, update maxDistance and the farthest points
            if (dist > maxDistance) {
                maxDistance = dist;
                min_point = point1;
                max_point = point2;
            }
        }
    }
}
// 新的函数，封装代码
std::vector<my_point> computeClusterEndpoints(const pcl::PointCloud<pcl::PointXYZ>::Ptr& cloud,
                                                std::vector<pcl::PointIndices>& clusters,
                                                std::vector<LineShow>& Line_result,
                                                float z_limit,
                                                float z_max,
                                                double x_limits) {   
    std::vector<my_point> result;
    int cluster_id = 0;
    for (const auto& cluster : clusters)
    {
        // 提取当前簇的点云子集
        pcl::PointCloud<pcl::PointXYZ>::Ptr cluster_cloud(new pcl::PointCloud<pcl::PointXYZ>());
        for (const auto& idx : cluster.indices)
        {
            pcl::PointXYZ point;
            point.x = cloud->points[idx].x;
            point.y = cloud->points[idx].y;
            point.z = cloud->points[idx].z;
            cluster_cloud->points.push_back(point);
        }



        pcl::PointCloud<pcl::PointXYZ>::Ptr filtered_cloud(new pcl::PointCloud<pcl::PointXYZ>());
        pcl::StatisticalOutlierRemoval<pcl::PointXYZ> sor;
        sor.setInputCloud(cluster_cloud);
        sor.setMeanK(50);
        sor.setStddevMulThresh(5.0);
        sor.filter(*filtered_cloud);

        std::stringstream ss;
        ss << "/home/gk/线段vf2/line_small_ws/src/laser_scan/PCD" << "/" << cluster_id << ".pcd";
        //pcl::io::savePCDFileBinaryCompressed(ss.str(), *filtered_cloud);

        float min_z = std::numeric_limits<float>::max();
        pcl::PointCloud<pcl::PointXYZ>::Ptr projected_cloud(new pcl::PointCloud<pcl::PointXYZ>());
        for (auto& point : filtered_cloud->points) {
            if (point.z < z_limit) {
                projected_cloud->points.push_back(point);
            }
            if (point.z < min_z) {
                min_z = point.z;
            }
        }

        for (auto& point : projected_cloud->points) {
            point.z = min_z; // 投影到地面
        }
        if(projected_cloud->size()<1 || min_z>(z_limit-0.2))continue;
        pcl::search::KdTree<pcl::PointXYZ>::Ptr tree(new pcl::search::KdTree<pcl::PointXYZ>());
        tree->setInputCloud(projected_cloud);

        std::vector<pcl::PointIndices> cluster_indices;
        pcl::EuclideanClusterExtraction<pcl::PointXYZ> ec;
        ec.setClusterTolerance(0.5);  ////改（1）
        ec.setMinClusterSize(2);
        ec.setMaxClusterSize(25000);
        ec.setSearchMethod(tree);
        ec.setInputCloud(projected_cloud);
        ec.extract(cluster_indices);

        for (const auto& indices : cluster_indices) {
            LineShow my_Line;
            pcl::PointXYZ min_point, max_point;
            findTwoFarthestPoints(projected_cloud,indices,min_point,max_point);
            float dispoints = computeDistance(min_point,max_point);
            if (dispoints < 0.5)
            {
                continue;
            }
            my_point min_my_point = {min_point, calculateHeight(min_point, cluster_cloud,min_z,z_max),cluster_id,0};
            //std::cout<<"length: "<<calculateHeight(min_point, cluster_cloud)<<std::endl;
            my_point max_my_point = {max_point, calculateHeight(max_point, cluster_cloud,min_z,z_max),cluster_id,1};
            //std::cout<<"length: "<<calculateHeight(max_point, cluster_cloud)<<std::endl;
            my_Line.corners[0]={min_point.x,min_point.y,min_point.z};
            my_Line.corners[1]={max_point.x,max_point.y,max_point.z};
            if((min_point.x-x_limits)>(-0.5) || (min_point.x+3)<0.5 || (fabs(min_point.y)-15)>(-0.5) || (max_point.x-x_limits)>(-0.5) || (max_point.x+3)<0.5 || (fabs(max_point.y)-15)>(-0.5)  ) my_Line.flag = true;
            else my_Line.flag = false;
            Line_result.push_back(my_Line);
            if (min_my_point.length>1.2)
            {
                result.push_back(min_my_point);
            }
            if (max_my_point.length>1.2)
            {
                result.push_back(max_my_point);
            }
            cluster_id++;
        }
    }
    return result;

}


void fitPointsToPlane(pcl::PointCloud<pcl::PointXYZ>::Ptr& cloud, pcl::PointIndices& region_clusters , const Eigen::Vector3f& normal, const Eigen::Vector3f& centroid) {
    for (const auto& index : region_clusters.indices) {

    //for (auto& point : cloud->points) {
        // 计算点到平面的距离
        float distance = normal.dot(Eigen::Vector3f(cloud->points[index].x,cloud->points[index].y, cloud->points[index].z) - centroid);
        // 计算投影后的点
        Eigen::Vector3f projected_point = Eigen::Vector3f(cloud->points[index].x, cloud->points[index].y, cloud->points[index].z) - distance * normal;
        // 更新点的坐标
        cloud->points[index].x = projected_point[0];
        cloud->points[index].y = projected_point[1];
        cloud->points[index].z = projected_point[2];
    }
}

void clusterAndSavePointClouds(
    pcl::PointCloud<pcl::PointXYZ>::Ptr& input_cloud,
    std::vector<pcl::PointIndices>& clusters)
{
    pcl::search::Search<pcl::PointXYZ>::Ptr tree(new pcl::search::KdTree<pcl::PointXYZ>);
    pcl::PointCloud<pcl::Normal>::Ptr normals(new pcl::PointCloud<pcl::Normal>);
    pcl::NormalEstimation<pcl::PointXYZ, pcl::Normal> normal_estimator;
    normal_estimator.setSearchMethod(tree);
    normal_estimator.setInputCloud(input_cloud);
    normal_estimator.setKSearch(50);
    normal_estimator.compute(*normals);

    pcl::RegionGrowing<pcl::PointXYZ, pcl::Normal> reg;
    reg.setMinClusterSize(500);
    reg.setMaxClusterSize(1000000);
    reg.setSearchMethod(tree);
    reg.setNumberOfNeighbours(10);
    reg.setInputCloud(input_cloud);
    reg.setInputNormals(normals);
    reg.setSmoothnessThreshold(5.0 / 180.0 * M_PI);
    reg.setCurvatureThreshold(1.0);

    std::vector<pcl::PointIndices> region_clusters;
    reg.extract(region_clusters);

    //std::cout << "聚类数量: " << region_clusters.size() << std::endl;
    
    for (size_t i = 0; i < region_clusters.size(); ++i) {
        pcl::PointCloud<pcl::PointXYZ>::Ptr cluster_cloud(new pcl::PointCloud<pcl::PointXYZ>);
        int num=0;
        for (const auto& index : region_clusters[i].indices) {
            if(input_cloud->points[index].z<0.2)num+=1;
            cluster_cloud->points.push_back(input_cloud->points[index]);
        }
        //std::cout<<"num: "<<num<<std::endl;
        if(num<10)continue;
        // 保存当前聚类的平面方程
        Eigen::Vector4f centroid;
        pcl::compute3DCentroid(*input_cloud, region_clusters[i].indices, centroid);
        Eigen::Vector3f cluster_centroid = centroid.head<3>();

        // 使用SVD计算平面的法向量
        std::vector<Eigen::Vector3f> points;
        for (int idx : region_clusters[i].indices) {
            const auto& point = input_cloud->points[idx];
            points.push_back(Eigen::Vector3f(point.x, point.y, point.z));
        }

        Eigen::MatrixXf centered(points.size(), 3);
        for (size_t j = 0; j < points.size(); ++j) {
            centered.row(j) = points[j] - cluster_centroid;
        }
        Eigen::JacobiSVD<Eigen::MatrixXf> svd(centered, Eigen::ComputeThinU | Eigen::ComputeThinV);
        Eigen::Vector3f normal = svd.matrixV().col(2);
        if (normal.dot(Eigen::Vector3f::UnitZ()) < 0) normal = -normal;
        if (normal.z() > 0.1 || cluster_centroid.z() > 2.0) {
            region_clusters.erase(region_clusters.begin() + i);
            --i; 
            continue;
        }
        // 将点拟合到平面上
        fitPointsToPlane(input_cloud,region_clusters[i], normal, cluster_centroid);
    }

    clusters = region_clusters;
}

void rotatePointCloud(pcl::PointCloud<pcl::PointXYZ>::Ptr& cloud, 
                      Eigen::Quaternionf& rotation_quaternion,
                      int z_offset) {
    // 遍历点云中的每个点并应用旋转
    for (auto& point : *cloud) {
        // 将点转换为Eigen向量
        Eigen::Vector3f point_vec(point.x, point.y, point.z);
        
        // 应用旋转
        point_vec = rotation_quaternion * point_vec;
        
        // 更新点坐标
        point.x = point_vec.x()-z_offset;
        point.y = point_vec.y()-z_offset;
        point.z = point_vec.z()-z_offset;
    }
}

void reverse_rotatePoint(std::vector<LineShow> &Line_result,
                      Eigen::Quaternionf& rotation_quaternion,
                      int z_offset) 
{
    for (auto&line : Line_result)
    {
         // 应用旋转
        line.corners[0] = rotation_quaternion.inverse() * line.corners[0];
        line.corners[1] = rotation_quaternion.inverse() * line.corners[1];          
    }
}


std::vector<LineShow> getPlaneLineCorner(int  pcd_num, double last_point,const sensor_msgs::PointCloud2& cloud_msg, Eigen::Quaternionf &rotation_quaternion_grav, int z_offset)
{

    pcl::PointCloud<pcl::PointXYZ>::Ptr cloud(new pcl::PointCloud<pcl::PointXYZ>);
    pcl::fromROSMsg(cloud_msg, *cloud);
    auto start = std::chrono::high_resolution_clock::now();

    // 建滤波器对象
    // pcl::VoxelGrid<pcl::PointXYZ> voxel_grid_filter;
    // voxel_grid_filter.setInputCloud(cloud);
    // voxel_grid_filter.setLeafSize(0.03,0.03,0.03); // 设置体素大小,即voxel_size
    // voxel_grid_filter.filter(*cloud);
    //pcl::io::savePCDFile("/home/gk/线段vf2/line_small_ws/src/laser_scan/pcd/0.pcd", *cloud);

    rotatePointCloud(cloud,rotation_quaternion_grav,0); ////进行旋转



    //pcl::io::savePCDFile("/home/gk/线段vf2/line_small_ws/src/laser_scan/pcd/1.pcd", *cloud);

    pcl::PassThrough<pcl::PointXYZ> pass;
    pass.setInputCloud(cloud);
    pass.setFilterFieldName("x");
    double x_d =10;
    pass.setFilterLimits(-6, x_d);
    pass.filter(*cloud);
    pass.setFilterFieldName("y");
    pass.setFilterLimits(-15.0, 15.0);
    pass.filter(*cloud);

    double x_limits = x_d;

    // pcl::io::savePCDFile("/home/gk/线段vf2/line_small_ws/src/laser_scan/pcd/2.pcd", *cloud);
    std::ostringstream oss;
    oss << "/home/gk/线段vf2/line_small_ws/src/laser_scan/pcd/" 
        << pcd_num << ".pcd";
        
    pcl::io::savePCDFile(oss.str(), *cloud);
    pcd_num++;

    float z_min = cloud->points[0].z;
    float z_max = cloud->points[0].z;

    // 遍历所有点，更新最大值和最小值
    for (const auto& point : *cloud) {
        if (point.z < z_min) z_min = point.z;
        if (point.z > z_max) z_max = point.z;
    }

    if (z_min<-1.5)
    {
        z_min = -0.9;
    }

    float z_project_limit = z_min + 0.5;
    float z_filter = z_min + 2.2;   ///根据实际改

    pass.setFilterFieldName("z");
    pass.setFilterLimits(z_min, z_filter);
    pass.filter(*cloud);

    //pcl::io::savePCDFile("/home/gk/线段vf2/line_small_ws/src/laser_scan/pcd/3.pcd", *cloud);

    std::vector<pcl::PointIndices> clusters;
    clusterAndSavePointClouds(cloud, clusters);

    auto end1 = std::chrono::high_resolution_clock::now();

    std::vector<LineShow> Line_result;
    std::vector<my_point> point_result = computeClusterEndpoints(cloud,clusters,Line_result,z_project_limit ,z_filter,x_limits);

    std::vector<my_point> mergedResult = mergePoints(point_result);
   
    modifyLines(Line_result);
    
    make_Line(mergedResult,Line_result,x_limits);

    std::chrono::duration<double> t1 = end1 - start;
    //std::cout << "所需时间: " << t1.count() << " 秒。" << std::endl;

    reverse_rotatePoint(Line_result,rotation_quaternion_grav,0);
    return Line_result;
}
};
}
#endif


