// SPDX-License-Identifier: BSD-3-Clause
//
// updateTimingFromPtGraph implementation. See IstaWriteback.hh.
// Extracted verbatim from the original lrf NetlistTransformation.cc.

#include "IstaWriteback.hh"

#include "PtGraph.hh"
#include "lgista/LrfClass.hh"
#include "sta/Graph.hh"

namespace lgista {

void updateTimingFromPtGraph(PtGraph* pt_graph, bool include_output_loads)
{
  auto write = [pt_graph](PtVertex& vertex) {
    if (auto* base = vertex.vertex()) {
      pt_graph->writeSlewToGraph(vertex, base);
      pt_graph->writePathsToGraph(vertex, base);
    }
  };
  for (sta::VertexId vertex_id : pt_graph->sortedVertexIds()) {
    PtVertex& pt_vertex = pt_graph->ptVertex(vertex_id);
    if (!pt_vertex.vertex())
      continue;
    PtVertexType type = pt_vertex.type();
    if (type == PtVertexType::RefInput || type == PtVertexType::RefOutput
        || type == PtVertexType::SiblingLoad) {
      write(pt_vertex);
    }
    if (include_output_loads && type == PtVertexType::RefOutput) {
      PtVertexOutEdgeIterator edges(vertex_id, pt_graph);
      while (edges.hasNext()) {
        auto& edge = edges.next();
        if (edge.isWire())
          write(pt_graph->ptVertex(edge.ptToId()));
      }
    }
  }
}

}  // namespace lgista
