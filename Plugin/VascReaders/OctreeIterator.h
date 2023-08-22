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
	std::stack<Node> stack;
public:
	/*!
	  constructs a same-depth/same-level traversal,
	  return all nodes at the specified levels, if no node exists at the level, the next higher node is returned
	*/
	Full_Level_iterator(std::size_t depth, Node root);

	Node next();
};


class Min_max_iterator : public My_Octree_iterator {

private:
	std::stack<Node> stack;
	std::function<bool(const Node& node)> test;
public:
	/*!
	  Returns only leaves that satisfy the condition provided in `std::function condition`.
	  If the condition is not satisfied for a node, all children of the node are skipped to speed up the traversal.
	*/
	Min_max_iterator(Node root, std::function<bool(const Node& node)> condition);

	Node next();
};



class Subtree_iterator : public My_Octree_iterator {

private:
	Octree* octree;
	int level;
	int start_level;
	Point point;
	CGAL::Orthtrees::Leaves_traversal traversal;
	bool first;
	Node last;
public:
	/*!
	  Returns the subtree that contains the specified point
	*/
	Subtree_iterator(Octree* octree, Point point, int level);

	Node next();
};



/*
  Traverses the subtree rooted at `root`.
  All non-leave nodes are ignored.
 */
struct Subtree_leaves_traversal {

	template <typename Node>
	Node first(Node root) const {

		return CGAL::Orthtrees::deepest_first_child(root);
	}

	template <typename Node>
	Node next(Node n) const {

		Node next = CGAL::Orthtrees::deepest_first_child(CGAL::Orthtrees::next_sibling(n));

		return next;
	}
};


#endif
