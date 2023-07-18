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
			todo.push(root[std::size_t(Node::Degree::value - 1 - i)]);
	}

Node Full_Level_iterator::next() {
		while (!todo.empty())
		{
			Node node = todo.top();
			todo.pop();

			if (node.depth() == depth || node.is_leaf()) {
				return node;
			}

			if (!node.is_leaf())
				for (int i = 0; i < Node::Degree::value; ++i)
					todo.push(node[std::size_t(Node::Degree::value - 1 - i)]);
		}
		return Node();
	}


