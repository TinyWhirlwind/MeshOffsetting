/**
 * @file TestSlicer.h
 * @author zhangpingping
 * @date 2026-11-19
 * @brief
 *
 */
#ifndef MESHOFFSETTING_TEST_H
#define MESHOFFSETTING_TEST_H
#include "base_type.h"

#include <cstdint>
#include <filesystem>
#include <iomanip>
#include <limits>
#include <locale>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#include <gdiplus.h>
#include <cwchar>
#ifdef _MSC_VER
#pragma comment(lib, "gdiplus.lib")
#endif
#endif

namespace meshoffsetting
{
	class TestSlicer
	{
	public:
		TestSlicer() = default;
		~TestSlicer() = default;
		TestSlicer(const TestSlicer&) = delete;
		TestSlicer& operator=(const TestSlicer&) = delete;

		void SetSize(int x, int y, int z)
		{
			_size_x = x;
			_size_y = y;
			_size_z = z;
		}

		void GetLayerNode(int) {}
		void SetLayerNode(int, const std::vector<Point3m>&) {}

		void SetSliceGridOutputDirectory(const std::filesystem::path& directory)
		{
			if (!directory.empty())
			{
#ifdef _WIN32
				std::filesystem::create_directories(directory);
#else
				throw std::runtime_error("Slice grid PNG export requires Windows");
#endif
			}
			_slice_grid_directory = directory;
		}

		bool SliceGridOutputEnabled() const
		{
			return !_slice_grid_directory.empty();
		}

		template <typename SampleNode, typename ContourNodes>
		void WriteSliceGridImage(
			int layer, Scalarm z, const Point3m& origin, Scalarm cell_width,
			SampleNode sample_node, const ContourNodes& contour_nodes,
			const std::vector<std::size_t>& candidate_cells) const
		{
#ifdef _WIN32
			std::ostringstream filename;
			filename.imbue(std::locale::classic());
			if (layer >= 0)
				filename << "layer_" << std::setfill('0') << std::setw(6) << layer;
			else
				filename << "z_" << std::setprecision(std::numeric_limits<Scalarm>::max_digits10) << z;
			filename << ".png";

			constexpr int spacing = 12;
			constexpr int margin = 8;
			constexpr int plot_top = 34;
			constexpr std::uint32_t grid_color = 0xfff08080;
			constexpr std::uint32_t outside_color = 0xffdc2626;
			constexpr std::uint32_t inside_color = 0xff2563eb;
			constexpr std::uint32_t unknown_color = 0xff808080;
			constexpr std::uint32_t contour_color = 0xff16a34a;
			constexpr std::uint32_t error_color = 0xffea580c;
			constexpr std::uint32_t missed_cell_color = 0xff9333ea;

			if (_size_x > (std::numeric_limits<int>::max() - 2 * margin) / spacing ||
				_size_y > (std::numeric_limits<int>::max() - plot_top - margin) / spacing)
				throw std::overflow_error("Slice grid image dimensions exceed the supported range");
			const auto image_x = [](Scalarm x) { return static_cast<float>(margin + x * spacing); };
			const auto image_y = [&](Scalarm y)
			{
				return static_cast<float>(plot_top + (_size_y - 1 - y) * spacing);
			};
			const int plot_width = (_size_x - 1) * spacing + 2 * margin;
			const int width = plot_width < 300 ? 300 : plot_width;
			const int height = (_size_y - 1) * spacing + plot_top + margin;
			SliceGridImage image(width, height);

			std::wostringstream title;
			title.imbue(std::locale::classic());
			if (layer >= 0)
				title << L"Layer " << layer << L"   ";
			title << L"Z " << std::setprecision(7) << z
				<< L"   Crossings " << contour_nodes.size();
			image.DrawLabel(margin, 8, title.str());

			for (int x = 0; x < _size_x; ++x)
				image.DrawLine(image_x(x), image_y(0), image_x(x), image_y(_size_y - 1), grid_color, 1);
			for (int y = 0; y < _size_y; ++y)
				image.DrawLine(image_x(0), image_y(y), image_x(_size_x - 1), image_y(y), grid_color, 1);

			enum class NodeSign { Unknown, Inside, Outside };
			const auto node_index = [this](int x, int y)
			{
				return static_cast<std::size_t>(x) * _size_y + y;
			};
			std::vector<NodeSign> signs(
				static_cast<std::size_t>(_size_x) * _size_y, NodeSign::Unknown);
			for (int x = 0; x < _size_x; ++x)
				for (int y = 0; y < _size_y; ++y)
				{
					Scalarm value = 0;
					if (sample_node(x, y, value))
						signs[node_index(x, y)] = value < 0 ? NodeSign::Inside : NodeSign::Outside;
				}

			// Candidate cells are stored in increasing XY grid index order.
			auto candidate = candidate_cells.begin();
			for (int x = 0; x + 1 < _size_x; ++x)
			{
				for (int y = 0; y + 1 < _size_y; ++y)
				{
					const std::size_t cell = static_cast<std::size_t>(x) * (_size_y - 1) + y;
					const bool is_candidate = candidate != candidate_cells.end() && *candidate == cell;
					if (is_candidate)
						++candidate;

					const NodeSign corners[] = {
						signs[node_index(x, y)], signs[node_index(x + 1, y)],
						signs[node_index(x, y + 1)], signs[node_index(x + 1, y + 1)]
					};
					bool has_unknown = false;
					bool has_inside = false;
					bool has_outside = false;
					for (NodeSign corner : corners)
					{
						has_unknown |= corner == NodeSign::Unknown;
						has_inside |= corner == NodeSign::Inside;
						has_outside |= corner == NodeSign::Outside;
					}

					std::uint32_t color = 0;
					if (is_candidate && has_unknown)
						color = error_color;
					else if (!is_candidate && !has_unknown && has_inside && has_outside)
						color = missed_cell_color;
					if (color)
						image.DrawCell(image_x(x), image_y(y + 1), spacing, color);
				}
			}

			for (int x = 0; x < _size_x; ++x)
			{
				for (int y = 0; y < _size_y; ++y)
				{
					const NodeSign sign = signs[node_index(x, y)];
					std::uint32_t color = unknown_color;
					if (sign == NodeSign::Inside)
						color = inside_color;
					else if (sign == NodeSign::Outside)
						color = outside_color;
					const float radius = sign == NodeSign::Inside ? 3.8f : 2.5f;
					image.DrawPoint(image_x(x), image_y(y), radius, color);
				}
			}

			const auto to_image_point = [&](const Point3m& point)
			{
				return Point2m(image_x((point.X() - origin.X()) / cell_width),
					image_y((point.Y() - origin.Y()) / cell_width));
			};
			for (std::size_t index = 0; index < contour_nodes.size(); ++index)
			{
				const auto& node = contour_nodes[index];
				const Point2m point = to_image_point(node.point);
				for (std::size_t neighbour : node.neighbours)
				{
					if (neighbour <= index)
						continue;
					const Point2m end = to_image_point(contour_nodes[neighbour].point);
					image.DrawLine(point.X(), point.Y(), end.X(), end.Y(), contour_color, 2);
				}
			}
			for (const auto& node : contour_nodes)
			{
				const Point2m point = to_image_point(node.point);
				image.DrawPoint(point.X(), point.Y(), 2.8f, 0xffffffff);
				image.DrawPoint(point.X(), point.Y(), 2.2f, contour_color);
			}
			for (const auto& node : contour_nodes)
			{
				if (node.neighbours.size() == 2)
					continue;
				const Point2m point = to_image_point(node.point);
				image.DrawRing(point.X(), point.Y(), 5, error_color);
			}
			image.Save(_slice_grid_directory / filename.str());
#endif
		}

	private:
#ifdef _WIN32
		class SliceGridImage
		{
		public:
			SliceGridImage(int width, int height)
				: _bitmap(CreateBitmap(width, height)), _graphics(_bitmap.get())
			{
				if (_bitmap->GetLastStatus() != Gdiplus::Ok ||
					_graphics.Clear(Gdiplus::Color(0xffffffff)) != Gdiplus::Ok)
					throw std::runtime_error("Cannot allocate the slice grid image");
				_graphics.SetSmoothingMode(Gdiplus::SmoothingModeAntiAlias);
				_graphics.SetPixelOffsetMode(Gdiplus::PixelOffsetModeHalf);
			}

			void DrawLabel(float x, float y, const std::wstring& label)
			{
				const Gdiplus::Font font(L"Segoe UI", 13, Gdiplus::FontStyleRegular, Gdiplus::UnitPixel);
				const Gdiplus::SolidBrush brush(Gdiplus::Color(0xff171717));
				_graphics.DrawString(label.c_str(), -1, &font, Gdiplus::PointF(x, y), &brush);
			}

			void DrawLine(float x1, float y1, float x2, float y2, std::uint32_t color, float width)
			{
				const Gdiplus::Pen pen(Gdiplus::Color(color), width);
				_graphics.DrawLine(&pen, x1, y1, x2, y2);
			}

			void DrawCell(float x, float y, float size, std::uint32_t color)
			{
				const Gdiplus::SolidBrush fill(Gdiplus::Color((color & 0x00ffffff) | 0x33000000));
				const Gdiplus::Pen pen(Gdiplus::Color(color), 1);
				_graphics.FillRectangle(&fill, x, y, size, size);
				_graphics.DrawRectangle(&pen, x, y, size, size);
			}

			void DrawPoint(float x, float y, float radius, std::uint32_t color)
			{
				const Gdiplus::SolidBrush brush{ Gdiplus::Color(color) };
				_graphics.FillEllipse(&brush, x - radius, y - radius, 2 * radius, 2 * radius);
			}

			void DrawRing(float x, float y, float radius, std::uint32_t color)
			{
				const Gdiplus::Pen pen(Gdiplus::Color(color), 1.5f);
				_graphics.DrawEllipse(&pen, x - radius, y - radius, 2 * radius, 2 * radius);
			}

			void Save(const std::filesystem::path& path)
			{
				_graphics.Flush(Gdiplus::FlushIntentionSync);
				if (_bitmap->Save(path.c_str(), &PngEncoder(), nullptr) != Gdiplus::Ok)
					throw std::runtime_error("Cannot save slice grid PNG: " + path.string());
			}

		private:
			struct GdiPlusRuntime
			{
				GdiPlusRuntime()
				{
					Gdiplus::GdiplusStartupInput input;
					if (Gdiplus::GdiplusStartup(&token, &input, nullptr) != Gdiplus::Ok)
						throw std::runtime_error("Cannot initialize the PNG export backend");
				}

				~GdiPlusRuntime()
				{
					Gdiplus::GdiplusShutdown(token);
				}

				ULONG_PTR token = 0;
			};

			static std::unique_ptr<Gdiplus::Bitmap> CreateBitmap(int width, int height)
			{
				static const GdiPlusRuntime runtime;
				return std::make_unique<Gdiplus::Bitmap>(width, height, PixelFormat24bppRGB);
			}

			static const CLSID& PngEncoder()
			{
				static const CLSID png = []()
				{
					UINT count = 0;
					UINT bytes = 0;
					if (Gdiplus::GetImageEncodersSize(&count, &bytes) == Gdiplus::Ok && bytes > 0)
					{
						auto storage = std::make_unique<unsigned char[]>(bytes);
						auto* encoders = reinterpret_cast<Gdiplus::ImageCodecInfo*>(storage.get());
						if (Gdiplus::GetImageEncoders(count, bytes, encoders) == Gdiplus::Ok)
						{
							for (UINT i = 0; i < count; ++i)
								if (std::wcscmp(encoders[i].MimeType, L"image/png") == 0)
									return encoders[i].Clsid;
						}
					}
					throw std::runtime_error("Windows PNG encoder is unavailable");
				}();
				return png;
			}

			std::unique_ptr<Gdiplus::Bitmap> _bitmap;
			Gdiplus::Graphics _graphics;
		};
#endif
		int _size_x = 0;
		int _size_y = 0;
		int _size_z = 0;
		std::filesystem::path _slice_grid_directory;
		std::vector<std::pair<int, std::vector<Point3m>>> xoy_node_list;
	};
}

#endif
