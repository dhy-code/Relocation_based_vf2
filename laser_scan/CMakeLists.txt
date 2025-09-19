cmake_minimum_required(VERSION 3.0.2)
project(laser_scan)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_FLAGS "-std=c++17 -Wfatal-errors")
set(CMAKE_CXX_FLAGS_RELEASE "-O3 -Wall -g")
set(EIGEN_INCLUDE_DIR "/usr/include/eigen3")
include_directories(${EIGEN_INCLUDE_DIR})
find_package(catkin REQUIRED COMPONENTS
  tf  tf_conversions tf2_sensor_msgs tf2_geometry_msgs
  roscpp rospy std_msgs pcl_conversions pcl_ros
  sensor_msgs
  nav_msgs
  std_msgs
  geometry_msgs
  message_filters
  message_generation
)

add_message_files(
  FILES
  LineShow.msg
  LineShowArray.msg
)

generate_messages(
 DEPENDENCIES
 std_msgs
 std_msgs
 nav_msgs
)



find_package(Boost REQUIRED COMPONENTS system thread)
include_directories(${Boost_INCLUDE_DIRS})
find_package(yaml-cpp REQUIRED)
include_directories(${YAML_CPP_INCLUDE_DIR})

find_package(PCL REQUIRED)
find_package(Eigen3 REQUIRED)
#find_package(Ceres REQUIRED)
find_package(OpenMP REQUIRED)
#find_package(GTSAM REQUIRED)
find_package(OpenCV REQUIRED)
find_package(OpenMP REQUIRED)


set(GTSAM_LIBRARIES gtsam)
find_package(Eigen3 3.3.4 REQUIRED)
include_directories(${EIGEN3_INCLUDE_DIR})


include_directories(
        #include
        ./src/utility
        ./src/include
        ${catkin_INCLUDE_DIRS}
        ${PCL_INCLUDE_DIRS}
        ${EIGEN3_INCLUDE_DIR}
        #${CERES_INCLUDE_DIR}
        #${GTSAM_INCLUDE_DIR}
        ${OpenCV_INCLUDE_DIRS}

)


catkin_package(
        CATKIN_DEPENDS sensor_msgs roscpp nav_msgs geometry_msgs rospy std_msgs pcl_conversions pcl_ros

)


add_executable(Submap_generator src/Submap_generator.cc src/submap/submaps.cpp )
target_compile_options(Submap_generator PRIVATE ${OpenMP_CXX_FLAGS})
target_link_libraries(Submap_generator ${catkin_LIBRARIES} ${Boost_LIBRARIES} ${PCL_LIBRARIES} ${CERES_LIBRARIES} ${OpenMP_CXX_FLAGS})


add_executable(Submap_generator_small src/Submap_generator_small.cc src/submap/submaps_small.cpp )
target_compile_options(Submap_generator_small PRIVATE ${OpenMP_CXX_FLAGS})
target_link_libraries(Submap_generator_small ${catkin_LIBRARIES} ${Boost_LIBRARIES} ${PCL_LIBRARIES} ${CERES_LIBRARIES} ${OpenMP_CXX_FLAGS})

add_executable(icp src/icp.cpp  )
target_link_libraries(icp ${catkin_LIBRARIES} ${PCL_LIBRARIES} ${CERES_LIBRARIES})

add_executable(gicp src/gicp.cpp  )
target_link_libraries(gicp ${catkin_LIBRARIES} ${PCL_LIBRARIES} ${CERES_LIBRARIES})
