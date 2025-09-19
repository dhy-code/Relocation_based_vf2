计算两组匹配线段之间的相对位姿，返回4x4变换矩阵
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

// 计算两组匹配线段之间的相对位姿，返回4x4变换矩阵 (仅使用中点)
Eigen::Matrix4d calculateRelativeTransform(const LineGraph& pattern, 
                                         const LineGraph& target,
                                         const std::unordered_map<int, int>& matches,
                                         unordered_set<int>& false_ids) {
    Eigen::Matrix4d transform = Eigen::Matrix4d::Identity();
    
    if (matches.empty()) {
        return transform;
    }

    // 收集所有匹配线段的中点
    std::vector<Point3D> pattern_points;
    std::vector<Point3D> target_points;

    for (const auto& [p_id, t_id] : matches) {
        if (false_ids.count(p_id)) {
            std::cout << "error p_id : " << p_id << endl;
            continue;
        }
        
        const auto& p_seg = pattern.nodes[p_id].segment;
        const auto& t_seg = target.nodes[t_id].segment;
        
        pattern_points.push_back(calculateMid_point(p_seg));
        target_points.push_back(calculateMid_point(t_seg));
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

    // 构建协方差矩阵 (仅使用中点)
    Eigen::Matrix3d H = Eigen::Matrix3d::Zero();
    for (size_t i = 0; i < pattern_points.size(); ++i) {
        Eigen::Vector3d p(pattern_points[i].x - pattern_center.x,
                          pattern_points[i].y - pattern_center.y,
                          pattern_points[i].z - pattern_center.z);
        Eigen::Vector3d t(target_points[i].x - target_center.x,
                          target_points[i].y - target_center.y,
                          target_points[i].z - target_center.z);
        H += p * t.transpose();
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
    
    return transform;
}