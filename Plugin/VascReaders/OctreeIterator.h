#ifndef OCTREEITERATOR_H
#define OCTREEITERATOR_H


#include <myTypes.h>


class My_Octree_iterator {
public:
	virtual Node next() = 0;
	virtual ~My_Octree_iterator();
};


class Leaves_iterator : public My_Octree_iterator {

private:
	Octree* octree;
	Node_range node_range;
	CGAL::Traversal_iterator<Node> iter;
public:
	/*!
	  constructs a leaf traversal
	*/
	Leaves_iterator(Octree* octree);

	Node next();

};

class Full_Level_iterator : public My_Octree_iterator {

private:

	const std::size_t depth;
	std::stack<Node> todo;
public:
	/*!
	  constructs a same-depth/same-level traversal,
	  return all nodes at the specified levels, if no node exists at the level, the next higher node is returned
	*/
	Full_Level_iterator(std::size_t depth, Node root);

	Node next();
};


#endif
