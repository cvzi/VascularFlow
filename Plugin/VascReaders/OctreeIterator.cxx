#include "OctreeIterator.h"

My_Octree_iterator::~My_Octree_iterator() {
}

Leaves_iterator::Leaves_iterator(Octree* octree) {

	this->octree = octree;

	node_range = octree->traverse<CGAL::Orthtrees::Leaves_traversal>();

	iter = node_range.begin();

}

Node Leaves_iterator::next() {
	Node n = *iter;
	++iter;
	return n;
}


Full_Level_iterator::Full_Level_iterator(std::size_t depth, Node root) : depth(depth) {
	for (int i = 0; i < Node::Degree::value; ++i)
		stack.push(root[std::size_t(Node::Degree::value - 1 - i)]);
}

Node Full_Level_iterator::next() {
	while (!stack.empty())
	{
		Node node = stack.top();
		stack.pop();

		if (node.depth() == depth || node.is_leaf()) {
			return node;
		}

		if (!node.is_leaf())
			for (int i = 0; i < Node::Degree::value; ++i)
				stack.push(node[std::size_t(Node::Degree::value - 1 - i)]);
	}
	return Node();
}

Min_max_iterator::Min_max_iterator(Node root, std::function<bool(const Node& node)> condition) {
	this->test = condition;
	for (std::size_t i = 0; i < Node::Degree::value; ++i) {
		Node child = root[i];
		if (test(child)) {
			stack.push(child);
		}
	}
}

Node Min_max_iterator::next()
{
	while (!stack.empty())
	{
		Node node = stack.top();
		stack.pop();

		if (node.is_leaf()) {
			return node;
		}

		for (std::size_t i = 0; i < Node::Degree::value; ++i) {
			Node child = node[i];
			if (test(child)) {
				stack.push(child);
			}
		}
	}
	return Node();
}


Subtree_iterator::Subtree_iterator(Octree* octree, Point point, int level) {
	this->octree = octree;
	this->point = point;
	this->level = level;

	Node node = octree->locate(this->point);
	this->start_level = node.depth();

	// Go "level"-levels up
	for (int i = 0; i < level; i++) {
		node = node.parent();
		if (node.is_root()) {
			break;
		}
	}
	// Start leaf traversal from the node that is "level"-levels up from the point
	this->first = true;
	CGAL::Orthtrees::Leaves_traversal traversal = CGAL::Orthtrees::Leaves_traversal();
	this->last = traversal.first(node);
}

Node Subtree_iterator::next()
{
	if (this->first) {
		this->first = false;
	}
	else {
		this->last = traversal.next(this->last);
	}
	// Skip leaves that are to big (level too small)
	while (!this->last.is_null() && this->last.depth() < (this->start_level - level)) {
		this->last = traversal.next(this->last);
	}
	return this->last;
}
