cmake_minimum_required(VERSION 3.0.2)
project(vf2)


find_package(catkin REQUIRED COMPONENTS
  laser_scan
  roscpp
  rospy
  pcl_ros
  geometry_msgs
  message_generation
  livox_ros_driver
)

add_message_files(
  FILES
  ObjectInfo.msg
  v_objectinfo.msg
)

generate_messages(
  DEPENDENCIES
)

catkin_package(
  CATKIN_DEPENDS message_runtime 
)

###########
## Build ##
###########

## Specify additional locations of header files
## Your package locations should be listed before other locations
include_directories(
  include
  ${catkin_INCLUDE_DIRS}
  ${PCL_INCLUDE_DIRS}
)


# add_executable(save_vf2_graph src/save_vf2_graph.cpp include/ikd-Tree/ikd_Tree.cpp)
# target_link_libraries(save_vf2_graph
#   ${catkin_LIBRARIES}
#   ${PCL_LIBRARIES}
# )


add_executable(save_graph src/save_graph.cpp include/ikd-Tree/ikd_Tree.cpp)
target_link_libraries(save_graph
  ${catkin_LIBRARIES}
  ${PCL_LIBRARIES}
)


# add_executable(load_new src/load_new.cpp include/ikd-Tree/ikd_Tree.cpp)
# target_link_libraries(load_new
#   ${catkin_LIBRARIES}
#   ${PCL_LIBRARIES}
# )

add_executable(for_linenums_match src/for_linenums_match.cpp include/ikd-Tree/ikd_Tree.cpp)
target_link_libraries(for_linenums_match
  ${catkin_LIBRARIES}
  ${PCL_LIBRARIES}
)


# Add ransac matcher example executable
# add_executable(ransac_matcher_example 
#   src/ransac_matcher_example.cpp 
#   include/ikd-Tree/ikd_Tree.cpp
# )
# target_link_libraries(ransac_matcher_example
#   ${catkin_LIBRARIES}
#   ${PCL_LIBRARIES}
# )